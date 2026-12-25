function C = mvst_stabz_coefficients(P,d)
% SOSTOOLS can omit zero coefficients or return the terms out of order.
C = zeros(size(P,1),size(P,2),d+1);
if isnumeric(P)
    C(:,:,1) = P;
else
    deg = full(sum(P.degmat,2));
    A = full(P.coefficient);
    for k = 1:size(A,1)
        j = deg(k)+1;
        C(:,:,j) = C(:,:,j)+reshape(A(k,:),size(P));
    end
end
end
