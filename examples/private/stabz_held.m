function radii = stabz_held(A,B,C,D,K,Pi)
%STABZ_HELD  Sampled feedback in the two Chapter 5 examples.
% Each cell of A contains one drift. Row i of K is applied on observing
% mode i. During the hold the state is z = [x;u]. An empty Pi selects
% the alternating example, with a switch every 0.5 and a cycle of 1.
% The output uses unrounded gains. Check the printed gains separately.
markov = ~isempty(Pi);
if markov
    P = {[5 1;1 2],[5 1;1 1]};
else
    P = {[2 .5;.5 1],[2 .5;.5 1]};
    Pi = zeros(2);
end
Cz = [C D;zeros(1,3)];
for i = 1:2
    Az = [A{i} B;zeros(1,3)];
    F{i} = mvst_liftsym(Az,{Cz});
    assert(2*norm(Az,'fro')+norm(Cz,'fro')^2+norm(Pi,2)<9);
    fprintf('GAIN %d %d %.17g %.17g\n',markov,i,K(i,:));
end
H = blkdiag(F{:})+kron(Pi.',eye(6));
check_intervals(H,K,P);
if ~markov, check_phases(F,K(2,:)); end
% U maps the three independent entries in each plant moment to vec(X).
% R extracts the plant block from each augmented moment.
U = mvst_svecbasis(2); V = mvst_svecbasis(3); E = [eye(2);zeros(1,2)];
R = U.'*kron(E.',E.')*V;
for kind = 1:2
    gains = K;
    if kind==2, gains=round(K,3); end
    for i=1:2
        G = [eye(2);gains(i,:)];
        J{i} = V.'*kron(G,G)*U;
    end
    if markov
        % The Markov chain continues to evolve between samples.
        T = [.25 .5 1];
        for j=1:3
            M = blkdiag(R,R)*expm(T(j)*H)*blkdiag(J{:});
            r(j) = max(abs(eig(M)));
            fprintf('MJLS %d T %.3f %.12f\n',kind,T(j),r(j));
        end
        assert(all(r(1:2)<1) && r(3)>1,'Check the Markov sampling periods.');
    else
        % Sample at each switch using the incoming mode.
        M1 = R*expm(.5*F{1})*J{1};
        M2 = R*expm(.5*F{2})*J{2};
        r(1) = max(abs(eig(M2*M1)));
        fprintf('SW %d T 0.500 %.12f\n',kind,r(1));
        % With one sample per cycle at either phase, observe mode 2.
        % The command stays fixed during the three consecutive segments.
        phase = [.5 .99];
        for j=1:2
            a = phase(j);
            M = R*expm((a-.5)*F{2})*expm(.5*F{1})*expm((1-a)*F{2})*J{2};
            r(j+1) = max(abs(eig(M)));
            fprintf('PHASE %d phi %.2f %.12f\n',kind,a,r(j+1));
        end
        assert(all(r(1:2)<1) && r(3)>1,'Check the hold and switch times.');
    end
    if kind==1, radii=r; end
end
end

function check_intervals(H,K,P)
% Numerical check of the Bernstein coefficients on 0 < T <= 0.5.
% In the switched example this requires a sample at every switch.
% X(:,j+1) represents (H*)^j diag(P_i,0)/j! across the two modes.
V = mvst_svecbasis(3);
N = 20;
X = zeros(12,N+1);
for i=1:2
    assert(min(eig(P{i}))>0 && max(eig(P{i}))<6);
    W = blkdiag(P{i},0);
    X(6*(i-1)+(1:6),1) = V.'*W(:);
end
for j=1:N
    X(:,j+1) = H.'*X(:,j)/j;
end
assert(norm(X(:,1))<15 && norm(H,2)<9);
tail = 240*9^(N+1)*.5^N/(factorial(N+1)*(1-4.5/(N+2)));
assert(tail<.001);
margin = Inf;
for i=1:2
    rows = 6*(i-1)+(1:6);
    for s1=[-1 1]
        for s2=[-1 1]
            G = [eye(2);round(K(i,:),3)+.0005*[s1 s2]];
            assert(norm(G,'fro')^2<16);
            for k=0:N-1
                Y = zeros(6,1);
                for j=0:k
                    Y = Y-(nchoosek(k,j)/nchoosek(N-1,j))*.5^j*X(rows,j+2);
                end
                Q = G.'*reshape(V*Y,3,3)*G;
                margin = min(margin,min(eig((Q+Q.')/2)));
            end
        end
    end
end
assert(isfinite(margin) && margin>1/3,'Check the interval certificate.');
fprintf('160 Bernstein matrices, minimum eigenvalue %.9f, tail bound %.9f\n',margin,tail);
end

function check_phases(F,K2)
% At both phases only mode 2 is observed. Use the adjoint flow over
% each part of the cycle, with no intermediate control update.
phase = [.50 .99];
P = {[1 1.791;1.791 3.522],[1 1.759;1.759 3.730]};
V = mvst_svecbasis(3);
G = [eye(2);round(K2,3)];
tail = 3*100^2*16*5*4.5^37/(factorial(37)*(1-4.5/38));
assert(tail<1e-12);
for k = 1:2
    assert(min(eig(P{k}))>0 && norm(P{k},'fro')<5);
    a = phase(k);
    dt = [1-a .5 a-.5]; mode = [2 1 2];
    W = blkdiag(P{k},0);
    y = V.'*W(:);
    for j = 3:-1:1
        L = dt(j)*F{mode(j)}.';
        assert(norm(L,2)<4.5);
        x = y;
        for l = 36:-1:1, x = y+(L*x)/l; end
        y = x;
    end
    Z = reshape(V*y,3,3);
    margin = Inf;
    for s1=[-1 1]
        for s2=[-1 1]
            dG = [zeros(2);.0005*[s1 s2]];
            assert((norm(G,'fro')+norm(dG,'fro'))^2<16);
            if k==1
                Q = P{k}-(G+dG).'*Z*(G+dG);
            else
                % The exact adjoint is positive. Dropping dG'*Z*dG
                % gives an affine lower bound before Taylor approximation.
                Q = G.'*Z*G+G.'*Z*dG+dG.'*Z*G-P{k};
            end
            margin = min(margin,min(eig((Q+Q.')/2)));
        end
    end
    assert(isfinite(margin) && margin>1e-3,'Check the phase certificate.');
    fprintf('Phase %.2f, minimum margin %.9f\n',a,margin);
end
end
