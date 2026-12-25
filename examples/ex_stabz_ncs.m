function result = ex_stabz_ncs(writeFiles)
%EX_STABZ_NCS  Periodic sampled-data control with packet losses.
%   At each update the conditional probability of delivery is p.
%   A successful update sets u = K*x. A loss leaves u unchanged.
%   The first transmission occurs at Tbar. The initial input is zero.
%   The gain is designed for successful transmission at every sample.
%   The second-moment LMI and spectral radius include both outcomes.
%   Pass false to run the checks without writing figures or data.
if nargin == 0, writeFiles = true; end
A = [0 1; 0 0]; B = [0; 1]; Tbar = 0.2; p = 0.8;
Atil = [A B; zeros(1,3)];
F = expm(Tbar*Atil);
Ad = F(1:2,1:2); Bd = F(1:2,3);
rho = 0.7;
rc = mvst_stabz_sos(struct('A0',Ad,'B0',Bd),struct('type','discrete','rho',rho));
assert(rc.feas && isfinite(rc.slack),'No feasible discrete design was returned.');
Y = double(rc.info.Y); U = double(rc.info.U);
D = Ad*Y+Bd*U;
assert(min(eig([rho*Y D'; D Y]))>1e-7,'The discrete design failed verification.');
K = rc.Kfun(0);

% In pre-update coordinates the flow follows the Bernoulli reset.
V = mvst_svecbasis(3);
flow = V'*kron(F,F)*V;
Jopen = reset(zeros(1,2),p,V);
Jclosed = reset(K,p,V);
radOpen = max(abs(eig(flow*Jopen)));
M = flow*Jclosed;
radClosed = max(abs(eig(M)));
assert(radClosed<1,'The gain fails the stability test with packet losses.');

% Solve Z - Psi(Z) = I_3 on the symmetric subspace and check the LMI.
I = eye(3);
z = (eye(size(M))-M)\(V'*I(:));
Z = reshape(V*z,3,3);
Y = Z(1:2,1:2); U = K*Y;
W = sqrt(p)*F*[Y;U];
L = [Z-(1-p)*F*Z*F' W; W' Y];
assert(min(eig(Z))>0 && min(eig(L))>1e-8,'The packet delivery LMI failed verification.');
fprintf('Delivery probability %.3f, period %.3f, open radius %.6f, closed radius %.6f\n', ...
    p,Tbar,radOpen,radClosed);

% The paths start at [1;-1]. The moment curves use initial plant moment I_2.
N = 8;
[t,Xo,~] = paths(Atil,zeros(1,2),Tbar,p,N);
[~,Xc,Uc] = paths(Atil,K,Tbar,p,N);
[tc,trO] = moment(Atil,Jopen,Tbar,N,V);
[~,trC] = moment(Atil,Jclosed,Tbar,N,V);
result = struct('K',K,'Z',Z,'Tbar',Tbar,'p',p,'radOpen',radOpen, ...
    'radClosed',radClosed,'time',t,'x',Xc,'u',Uc,'traceTime',tc,'trace',trC);
if ~writeFiles, return; end

mvst_latexdefaults(); gc = mvst_gemcolors();
figdir = mvst_figdir();
mvst_stabfig(figdir,'ncs',t,Xo,Xc,Uc,tc,trO,trC,false,gc);
mvst_stabtable(figdir,'ncs');
w = mvst_texdata(fullfile(figdir,'data','ex_stabz_ncs.tex'));
w.num('StabzNcsOpen',radOpen); w.num('StabzNcsClosed',radClosed);
w.mat('StabzNcsK',K); w.num('StabzNcsTbar',Tbar); w.num('StabzNcsP',p);
w.close();
end

function J = reset(K,p,V)
G = [eye(2) zeros(2,1); K 0];
J = p*(V'*kron(G,G)*V)+(1-p)*eye(size(V,2));
end

function [t,X,U] = paths(Atil,K,Tbar,p,N)
% Evaluate the exact flow at each plotted point. Keep both limits at jumps.
stream = RandStream('mt19937ar','Seed',91);
nreal = 16; steps = 25;
z = repmat([1;-1;0],1,nreal);
t = zeros(1,1+N*(steps+1));
Z = zeros(3,numel(t),nreal);
Z(:,1,:) = reshape(z,3,1,nreal);
F = expm(Atil*Tbar/steps);
q = 1;
for k = 1:N
    for j = 1:steps
        z = F*z;
        q = q+1;
        t(q) = (k-1+j/steps)*Tbar;
        Z(:,q,:) = reshape(z,3,1,nreal);
    end
    received = rand(stream,1,nreal)<p;
    z(3,received) = K*z(1:2,received);
    t(q+1) = t(q);
    Z(:,q+1,:) = reshape(z,3,1,nreal);
    q = q+1;
end
X = Z(1:2,:,:); U = Z(3,:,:);
end

function [t,tr] = moment(Atil,J,Tbar,N,V)
% Start each interval just after the update. The plant block is continuous.
Z = diag([1 1 0]);
steps = 25;
t = (0:N*steps)*(Tbar/steps);
tr = zeros(size(t)); tr(1) = 2;
F = expm(Atil*Tbar/steps);
for k = 1:N
    for j = 1:steps
        Z = F*Z*F';
        tr((k-1)*steps+j+1) = trace(Z(1:2,1:2));
    end
    Z = reshape(V*(J*(V'*Z(:))),3,3);
end
end
