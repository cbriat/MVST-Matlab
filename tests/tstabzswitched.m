classdef tstabzswitched < matlab.unittest.TestCase
%TSTABZSWITCHED  Switched synthesis with an expansive reset.
    methods (Test)
        function timerAndResets(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'lib')));
            tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')>0, ...
                'Run mvst_setup with SOSTOOLS and SeDuMi.');
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
            [T,s] = ex_stabz_switched_sos(false);
            tol = 1e-5;
            tc.verifyEqual(T,0.636,'AbsTol',1e-12);
            tc.verifyGreaterThan(s.slack,tol);
            A = {[0 1;2 0.1],[0 1;-3 0.2]};
            B = [0;1];
            for i = 1:2
                Y = s.Y{i}; U = s.U{i};
                tc.assertLessThanOrEqual(max(full(Y.degmat(:))),2);
                tc.assertLessThanOrEqual(max(full(U.degmat(:))),2);
                D = A{i}*Y+B*U;
                V = 0.1*Y+0.55*B*U;
                H = [-D-D.' -V.'; -V Y];
                frozen = double(subs(H,s.th,1));
                tc.verifyGreaterThan(min(eig(frozen)),tol);
                E = double(subs(Y,s.th,1));
                F = double(subs(s.Y{3-i},s.th,0));
                tc.verifyGreaterThan(min(eig([E -1.1*E; -1.1*E F])),tol);
                G = H;
                G(1:2,1:2) = G(1:2,1:2)+diff(Y,s.th)/T;
                tc.checkInterval(G,s.th,tol);
                tc.checkInterval(Y,s.th,0.001);
                tc.checkInterval(eye(2)-Y,s.th,0);
            end
            % A separate integration of the rational gains gives 0.22332022.
            tc.verifyEqual(s.radius,0.22332022,'AbsTol',5e-5);
            tc.verifyGreaterThan(s.trace,0);
            tc.verifyEqual(s.trace(1),2,'AbsTol',1e-12);
            tc.verifyGreaterThanOrEqual(diff(s.time),0);
            k = find(diff(s.time)==0);
            tc.verifyEqual(s.time(k),(1:10)*T,'AbsTol',1e-12);
            tc.verifyEqual(k(end)+1,numel(s.time));
            tc.verifyEqual(s.trace(k+1)./s.trace(k),1.21*ones(1,10),'AbsTol',1e-12);
        end
    end
    methods (Access=private)
        function checkInterval(tc,H,th,tol)
            % Reconstruct the quadratic H(x) = C + x*B + x^2*A.
            C = double(subs(H,th,0));
            F = double(subs(H,th,1));
            A = 2*(F+C)-4*double(subs(H,th,0.5));
            B = F-C-A;
            % On [x,x+h] the middle Bernstein coefficient is
            % H(x)+(h/2)*H'(x). The other two are H(x) and H(x+h).
            n = 256;
            margin = min(eig(F));
            for j = 0:n-1
                x = j/n;
                L = C+x*(B+x*A);
                M = L+(B+2*x*A)/(2*n);
                margin = min([margin; eig(L); eig(M)]);
            end
            tc.verifyGreaterThan(margin,tol);
        end
    end
end
