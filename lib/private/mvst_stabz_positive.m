function ok = mvst_stabz_positive(C,a,threshold)
% Convert sum C_k t^k to the Bernstein basis on [0,1], then restrict
% to [a,1]. Convexity bounds the matrix by its Bernstein coefficients.
if ~isreal(C) || ~all(isfinite(C(:))), ok = false; return; end
d = size(C,3)-1;
B = zeros(size(C));
for i = 0:d
    b = C(:,:,1);
    ratio = 1;
    for k = 1:i
        ratio = ratio*(i-k+1)/(d-k+1);
        b = b+ratio*C(:,:,k+1);
    end
    B(:,:,i+1) = b;
end
if a > 0, [~,B] = split_interval(B,a); end
ok = verify_bernstein(B,threshold,16);
end

function ok = verify_bernstein(B,threshold,depth)
ok = false;
if ~all(isfinite(B(:))), return; end
N = size(B,3);
for k = 1:N
    A = B(:,:,k);
    roundoff = 64*eps(max(1,norm(A,'fro')));
    if ~isfinite(roundoff) || norm(A-A.','fro')>roundoff, return; end
    % A negative eigenvalue in a nonstrict inequality can correspond
    % to growth over a long interval. Allow exact zero eigenvalues.
    limit = threshold;
    if threshold ~= 0, limit = threshold + roundoff; end
    if min(eig(A/2+A.'/2)) < limit
        if k==1 || k==N || depth==0, return; end
        [left,right] = split_interval(B,0.5);
        ok = verify_bernstein(left,threshold,depth-1) && ...
             verify_bernstein(right,threshold,depth-1);
        return
    end
end
ok = true;
end

function [L,R] = split_interval(B,t)
% de Casteljau subdivision.
N = size(B,3);
L = B; R = B;
for k = 1:N-1
    B = (1-t)*B(:,:,1:end-1)+t*B(:,:,2:end);
    L(:,:,k+1) = B(:,:,1);
    R(:,:,N-k) = B(:,:,end);
end
end
