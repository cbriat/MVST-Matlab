function L = mvst_oc_generator(md,K)
% Second-moment generator of the mode under u = K*x, on symmetric matrices.
C = cell(1,md.Nc);
for j = 1:md.Nc
    C{j} = md.Ac(:,:,j) + md.Bc(:,:,j)*K;
end
L = mvst_liftsym(md.A+md.B*K,C);
if isfield(md,'Jf') && ~isempty(md.Jf)
    for j = 1:numel(md.lamf)
        L = L + md.lamf(j)*(mvst_liftsym(zeros(md.n),{md.Jf(:,:,j)}) - eye(size(L)));
    end
end
end
