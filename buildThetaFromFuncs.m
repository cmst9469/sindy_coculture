function [Theta, names] = buildThetaFromFuncs(S, featFuncs, mode, idx, nameMap)
% buildThetaFromFuncs
%   Builds a SINDy candidate-library matrix from a cell array of feature
%   function handles.

    if nargin < 3 || isempty(mode), mode = "none"; end
    N = numel(S.t);

    if nargin < 4 || isempty(idx)
        if mode == "crop"
            idx = 1:(N-1);
        else
            idx = 1:N;
        end
    end

    if nargin < 5
        nameMap = struct(); % empty => fallback to raw names
    end

    p = numel(featFuncs);

    % evaluate first to determine length
    v0 = featFuncs{1}(S);
    if mode == "crop"
        v0 = v0(idx);
    end
    n = numel(v0);

    Theta = zeros(n, p);
    names = cell(p,1);

    for j = 1:p
        f = featFuncs{j};
        v = f(S);

        if mode == "crop"
            v = v(idx);
        end

        if numel(v) ~= n
            error("Feature %d has inconsistent length.", j);
        end

        Theta(:,j) = v(:);

        % --- name auto-generation ---
        s = func2str(f);                    % e.g. "@(S)S.X.*S.AM"
        s = regexprep(s, '^@\(\w+\)', '');  % remove "@(S)"
        s = regexprep(s, '^\s*', '');       % trim

        % normalize operators / spacing
        s = strrep(s, '.*', '*');
        s = strrep(s, './', '/');
        s = strrep(s, '.^', '^');
        s = regexprep(s, '\s+', '');

        % convert "S.X" -> "[f_glc]" using nameMap, fallback to "[X]"
        % --- convert "S.FIELD" -> "[mapped]" using nameMap (version-safe) ---
        tok = regexp(s, 'S\.(\w+)', 'tokens');  % cell array of tokens
        if ~isempty(tok)
            % unique fields to avoid double work
            fields = unique(string([tok{:}]));
            for kk = 1:numel(fields)
                f = char(fields(kk));
                if isfield(nameMap, f)
                    rep = ['[' char(nameMap.(f)) ']'];
                else
                    rep = ['[' f ']'];
                end
                s = strrep(s, ['S.' f], rep);
            end
        end

        % (optional) prettier constant term name
        s = strrep(s, 'ones(size([t]))', '1');

        names{j} = s;
    end
end

function out = localMapField(field, nameMap)
    if isfield(nameMap, field)
        out = ['[' nameMap.(field) ']'];
    else
        out = ['[' field ']']; % fallback
    end
end
