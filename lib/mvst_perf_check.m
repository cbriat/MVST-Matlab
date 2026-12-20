function value = mvst_perf_check(prog,info,objective,checks)
%MVST_PERF_CHECK  Check the solver status and recovered performance inequalities.
%   Each entry {M,a,b} of CHECKS requires M >= 0 on [a,b] in normalized
%   time. Use {M,0,0} for a constant matrix. These are floating-point tests
%   with absolute tolerance 1e-6, including for the eigenvalues.
    if ~isstruct(info) || ~all(isfield(info,{'pinf','dinf','numerr'})) || ...
            ~all(isfinite([info.pinf info.dinf info.numerr])) || info.numerr >= 2
        error('mvst:perf:numerical','The solver did not return a usable solution.');
    end
    if info.pinf || info.dinf
        error('mvst:perf:infeasible','The solver reported infeasibility of the primal or dual problem.');
    end
    tol = 1e-6;
    value = double(sosgetsol(prog,objective));
    if ~isscalar(value) || ~isreal(value) || ~isfinite(value) || value < -tol
        error('mvst:perf:numerical','Invalid performance level.');
    end
    for k = 1:numel(checks)
        row = checks{k};
        M = row{1};
        if ~isnumeric(M), M = sosgetsol(prog,M); end
        if isnumeric(M) || isempty(M.varname)
            ok = positive(double(M),tol);
        else
            % Convert powers on [0,1] to Bernstein coefficients. Preserve
            % the matrix entries in the column order used by polynomial.
            c = full(M.coefficient);
            j = full(M.degmat);
            d = max(j);
            B = zeros(d+1,size(c,2));
            for i = 0:d
                w = [1 cumprod((i:-1:1)./(d:-1:d-i+1))];
                use = j<=i;
                B(i+1,:) = reshape(w(j(use)+1),1,[])*c(use,:);
            end
            if row{3}<1, [B,~] = split(B,row{3}); end
            if row{2}>0, [~,B] = split(B,row{2}/row{3}); end
            ok = checkInterval(B,size(M,1),tol,16);
        end
        if ~ok
            error('mvst:perf:numerical','Could not verify inequality %d on [%g,%g].',k,row{2},row{3});
        end
    end
    value = max(value,0);
end

function ok = positive(M,tol)
    ok = isreal(M) && all(isfinite(M(:))) && min(eig(full((M+M.')/2))) >= -tol;
end

function ok = checkInterval(B,n,tol,depth)
    % The polynomial is a convex combination of its coefficient matrices.
    % Bisect inconclusive intervals. The end coefficients are point values.
    ok = false;
    if ~positive(reshape(B(1,:),n,n),tol) || ~positive(reshape(B(end,:),n,n),tol), return; end
    for k = 2:size(B,1)-1
        if ~positive(reshape(B(k,:),n,n),tol)
            if depth==0, return; end
            [L,R] = split(B,0.5);
            ok = checkInterval(L,n,tol,depth-1) && checkInterval(R,n,tol,depth-1);
            return
        end
    end
    ok = true;
end

function [L,R] = split(B,t)
    L = B; R = B;
    for k = 2:size(B,1)
        B = (1-t)*B(1:end-1,:) + t*B(2:end,:);
        L(k,:) = B(1,:);
        R(end-k+1,:) = B(end,:);
    end
end
