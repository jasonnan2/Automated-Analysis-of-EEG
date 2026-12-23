function [project, assignTbl] = regroupByMetadata(project, meta, varargin)
% REGROUPBYMETADATA  Reassign subjects to groups using a metadata table.
%
%   [project, assignTbl] = regroupByMetadata(project, meta, Name, Value)
%
%   meta : table, or path to a .csv/.xlsx file, with up to four columns:
%            OrigGroup  current group name (required)
%            OrigName   current subject ID, as in subList (required)
%            NewGroup   optional; blank or absent = OrigGroup
%            NewName    optional; blank or absent = OrigName
%
%   'GroupOrder' - cell array of new group names, in order. Groups left out
%                  are excluded (default: existing groups, then new ones)
%   'Unmatched'  - subjects with no metadata row: 'keep' them unchanged
%                  (default), 'drop' them, or 'error'
%
%   Run this BEFORE creating ElectrodeObject or SourceObject.

p = inputParser;
addParameter(p, 'GroupOrder', {});
addParameter(p, 'Unmatched', 'keep');
parse(p, varargin{:});
opt = p.Results;
mode = validatestring(opt.Unmatched, {'keep','drop','error'});

if ~istable(meta)
    meta = readtable(meta, 'TextType', 'string', 'VariableNamingRule', 'preserve');
end
disp('Reordering Groups')
cols = meta.Properties.VariableNames;
assert(all(ismember({'OrigGroup','OrigName'}, cols)), ...
    'Metadata needs OrigGroup and OrigName columns.');
origGrp  = readColumn(meta, 'OrigGroup');
origName = readColumn(meta, 'OrigName');
newGrp   = readColumn(meta, 'NewGroup');
newName  = readColumn(meta, 'NewName');
newGrp(newGrp == "")   = origGrp(newGrp == "");
newName(newName == "") = origName(newName == "");

keys = origGrp + "|" + lower(origName);
assert(numel(unique(keys)) == numel(keys), 'Metadata has duplicate subject rows.');

oldNames = cellstr(project.info.groupNames);
vars = cellstr(project.info.variables);
dataFields = intersect({'electrodeData','sourceData'}, fieldnames(project), 'stable');
used = false(height(meta), 1);
assignTbl = table();
autoOrder = isempty(opt.GroupOrder);
if autoOrder
    order = unique([string(oldNames(:)); newGrp], 'stable');
else
    order = string(opt.GroupOrder);
end
order = cellstr(order(:))';
bad = order(~cellfun(@isvarname, order));
assert(isempty(bad), 'Invalid group name(s): %s', strjoin(bad, ', '));
present = false(size(order));

for d = 1:numel(dataFields)
    field = dataFields{d};
    old = project.(field);

    % Pool every subject, remembering where its data lives
    subs = strings(0,1); from = strings(0,1); to = strings(0,1); name = strings(0,1); pos = zeros(0,1);
    for g = 1:numel(oldNames)
        G = old.(oldNames{g});
        assert(~isfield(G, 'missingSubs'), ...
            'Data has already been cleaned. Regroup the raw project instead.');
        list = string(G.subList(:));
        for v = 1:numel(vars)
            assert(size(G.(vars{v}), 4) == numel(list), ...
                '%s.%s.%s does not match the length of subList.', field, oldNames{g}, vars{v});
        end
        for s = 1:numel(list)
            row = find(origGrp == oldNames{g} & lower(origName) == lower(strtrim(list(s))));
            if ~isempty(row)
                label = newGrp(row);
                rename = newName(row);
                used(row) = true;
            elseif strcmp(mode, 'keep')
                label = string(oldNames{g});
                rename = list(s);
            else
                label = "";
                rename = list(s);
            end
            subs(end+1,1) = list(s);
            from(end+1,1) = oldNames{g};
            to(end+1,1)   = label;
            name(end+1,1) = rename;
            pos(end+1,1)  = s;
        end
    end

    lost = to == "";
    if any(lost)
        msg = char(strjoin(from(lost) + "/" + subs(lost), ', '));
        if strcmp(mode, 'error')
            error('No group assignment for: %s', msg);
        end
        warning('Dropping unassigned subjects: %s', msg);
    end

    % Build the new groups
    new = struct();
    for g = 1:numel(order)
        sel = find(to == order{g});
        if isempty(sel)
            assert(autoOrder, 'Group "%s" has no subjects in %s.', order{g}, field);
            continue
        end
        present(g) = true;
        assert(numel(unique(lower(name(sel)))) == numel(sel), ...
            'Group "%s" would contain the same name twice. Set NewName.', order{g});

        for v = 1:numel(vars)
            parts = cell(1, numel(sel));
            for k = 1:numel(sel)
                src = old.(char(from(sel(k))));
                parts{k} = src.(vars{v})(:,:,:,pos(sel(k)));
            end
            new.(order{g}).(vars{v}) = cat(4, parts{:});
        end
        new.(order{g}).subList = cellstr(name(sel))';

        n = numel(sel);
        assignTbl = [assignTbl; table(repmat(string(field), n, 1), from(sel), subs(sel), to(sel), name(sel), ...
            'VariableNames', {'data','OrigGroup','OrigName','group','Subject'})];
    end
    project.(field) = new;
end

if any(~used)
    warning('%d metadata row(s) matched no subject in an included data set.', sum(~used));
end
project.info.groupNames = order(present);
end

function x = readColumn(meta, col)
% Text of a column, with "" for blank cells or an absent column
x = strings(height(meta), 1);
if ismember(col, meta.Properties.VariableNames)
    x = string(meta.(col));
    x(ismissing(x)) = "";
    x = strtrim(x(:));
end
end