classdef tstabzncs < matlab.unittest.TestCase
%TSTABZNCS  Periodic sampled-data control with packet losses.
    methods (Test)
        function deliveryAndLoss(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture(fullfile(root,'examples')));
            tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')>0, ...
                'Run mvst_setup with SOSTOOLS and SeDuMi.');
            s = ex_stabz_ncs(false);
            tc.verifyEqual([s.Tbar s.p s.radOpen],[0.2 0.8 1],'AbsTol',1e-12);
            tc.verifyEqual(round(s.K,3),[-5.928 -4.373],'AbsTol',1e-12);
            tc.verifyEqual(s.radClosed,0.77055686,'AbsTol',1e-5);
            % Use the full Kronecker representation, from one update to the next.
            F = [1 0.2 0.02; 0 1 0.2; 0 0 1];
            for K = [s.K; round(s.K,3)]'
                G = [eye(2) zeros(2,1); K' 0];
                H = 0.8*kron(G*F,G*F)+0.2*kron(F,F);
                tc.verifyLessThan(max(abs(eig(H))),0.771);
                tc.verifyGreaterThan(max(abs(eig(0.2*kron(G*F,G*F)+0.8*kron(F,F)))),1.5);
                tc.verifyLessThan(max(abs(eig(F(1:2,1:2)+F(1:2,3)*K')))^2,0.7);
            end
            G = [eye(2) zeros(2,1); s.K 0];
            Z = s.Z;
            tc.verifyGreaterThan(min(eig(Z)),0);
            tc.verifyEqual(Z-F*(0.8*G*Z*G'+0.2*Z)*F',eye(3),'AbsTol',1e-10);
            % Check the plant moment at each sampling instant.
            X = diag([1 1 0]);
            for k = 1:8
                X = F*X*F';
                sample = abs(s.traceTime-0.2*k)<1e-12;
                tc.verifyEqual(s.trace(sample),trace(X(1:2,1:2)),'AbsTol',1e-10);
                X = 0.8*G*X*G'+0.2*X;
            end
            % Check the two limits at each update and every intervening flow.
            j = find(diff(s.time)==0);
            tc.verifyEqual(s.time(j),0.2*(1:8),'AbsTol',1e-12);
            tc.verifyEqual(s.x(:,j,:),s.x(:,j+1,:),'AbsTol',1e-12);
            tc.verifyEqual(s.u(:,1,:),zeros(size(s.u(:,1,:))));
            x = reshape(s.x(:,j,:),2,[]);
            u = reshape(s.u(:,j,:),1,[]);
            next = reshape(s.u(:,j+1,:),1,[]);
            % Reproduce the delivery events independently of the trajectory.
            stream = RandStream('mt19937ar','Seed',91);
            received = rand(stream,size(s.u,3),numel(j))'<0.8;
            expected = u;
            expected(received(:)) = s.K*x(:,received(:));
            tc.verifyEqual(next,expected,'AbsTol',1e-12);
            tc.verifyGreaterThan(max(abs(next-u)),0.1);
            tc.verifyGreaterThan(max(abs(next-s.K*x)),0.1);
            d = find(diff(s.time)>0);
            tc.verifyEqual(s.u(:,d+1,:),s.u(:,d,:),'AbsTol',1e-12);
            dt = diff(s.time); dt = dt(d);
            x = s.x(:,d,:); u = s.u(:,d,:);
            tc.verifyEqual(s.x(1,d+1,:),x(1,:,:)+dt.*x(2,:,:)+0.5*dt.^2.*u,'AbsTol',1e-12);
            tc.verifyEqual(s.x(2,d+1,:),x(2,:,:)+dt.*u,'AbsTol',1e-12);
        end
    end
end
