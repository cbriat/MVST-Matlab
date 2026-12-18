classdef tperiodiccheck < matlab.unittest.TestCase
    % Independent calculations for the periodic covariance measures.
    methods (TestClassSetup)
        function paths(~)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root,fullfile(root,'lib'));
        end
    end
    methods (Test)
        function rotation(tc)
            % The original 200 plotting points miss every oscillation.
            w = 199*pi;
            s = struct('A',w*[0 -1;1 0],'Bw',eye(2),'C',[1 0], ...
                       'J',[0 0;10 0],'Tbar',1);
            r = mvst_perf(s,'peak');
            tc.verifyEqual(r.Pi,diag([0 100]),'AbsTol',1e-8);
            tc.verifyEqual(r.H2sq,50.5,'AbsTol',1e-8);
            tc.verifyEqual(max(r.lambda),1,'AbsTol',1e-8);
            % f(t) = t+100*sin(w*t)^2. The last local maximum is global.
            t = 397/398 + asin(1/(100*w))/(2*w);
            peak = t+100*sin(w*t)^2;
            tc.verifyTrue(r.peakConverged);
            tc.verifyLessThanOrEqual(r.e2psqLower,peak+1e-8);
            tc.verifyGreaterThanOrEqual(r.gamma,peak-1e-8);
            tc.verifyLessThanOrEqual(r.gamma-r.e2psqLower,1e-8*peak);
            tc.verifyEqual(r.gamma,r.p2psq,'AbsTol',1e-9);
            tc.verifyEqual(s.C*r.Pifun(t)*s.C.',peak,'AbsTol',1e-8);
        end

        function rotatingOutputs(tc)
            % Both outputs together give eigenvalues t and t+100.
            s = struct('A',199*pi*[0 -1;1 0],'Bw',eye(2),'C',eye(2), ...
                       'J',[0 0;10 0],'Tbar',1);
            r = mvst_perf(s,'peak');
            tc.verifyEqual(r.H2sq,101,'AbsTol',1e-8);
            tc.verifyEqual(r.e2psqLower,101,'AbsTol',1e-8);
            tc.verifyEqual(r.p2psqLower,102,'AbsTol',1e-8);
            tc.verifyGreaterThanOrEqual(r.e2psq,101-1e-8);
            tc.verifyGreaterThanOrEqual(r.p2psq,102-1e-8);
            tc.verifyTrue(r.peakConverged);
        end

        function endpoints(tc)
            % Pi(t)=(1/3+t)*diag(1,4), including the pre-jump limit.
            s = struct('A',zeros(2),'Tbar',1,'J',eye(2)/2);
            out = struct('Bw',diag([1 2]),'C',eye(2));
            r = mvst_perf(s,out,struct('npts',2,'nprofper',2));
            tc.verifyEqual(r.H2sq,25/6,'AbsTol',1e-11);
            tc.verifyEqual(r.e2psq,16/3,'AbsTol',1e-11);
            tc.verifyEqual(r.p2psq,20/3,'AbsTol',1e-11);
            tc.verifyEqual(r.profile.power(120:121),[20/3 5/3],'AbsTol',1e-11);
            tc.verifyTrue(r.peakConverged);
        end

        function stiff(tc)
            % Pi(t) = (1-exp(-2000*t))/2000. A two-point grid alone
            % cannot approximate the average power here.
            s = struct('A',-1000,'Tbar',1,'J',0,'Bw',1,'C',1);
            r = mvst_perf(s,'e2p',struct('npts',2));
            tc.verifyEqual(r.H2sq,(1-1/2000)/2000,'AbsTol',1e-12);
            tc.verifyEqual(r.gamma^2,1/2000,'AbsTol',1e-10);
            tc.verifyTrue(r.peakConverged);
        end

        function unstable(tc)
            s = struct('A',0,'Bw',1,'C',1,'Tbar',1);
            for j = [1 2]
                s.J = j;
                tc.verifyError(@()mvst_perf(s,'h2'),'mvst:perf:unstable');
                tc.verifyError(@()mvst_perf(s,s),'mvst:perf:unstable');
            end
            s = struct('A',7*[0 -1;1 0],'Bw',eye(2),'C',eye(2), ...
                       'J',eye(2),'Tbar',1);
            tc.verifyError(@()mvst_perf(s,'peak'),'mvst:perf:unstable');
        end
    end
end
