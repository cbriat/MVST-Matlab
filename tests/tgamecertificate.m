classdef tgamecertificate < matlab.unittest.TestCase
    % Check the recovered gains in the original state coordinates.
    methods (TestClassSetup)
        function paths(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root,fullfile(root,'lib'));
            tc.assumeTrue(exist('sosprogram','file')==2 && exist('sedumi','file')>0);
        end
    end
    methods (Test)
        function unchangedStorage(tc)
            s = struct('A0',-2,'Bu',1,'Bw',1);
            g = struct('Q',1,'Ru',1,'gamma',2);
            for regime = {'periodic','minimum','range'}
                d=struct('type',regime{1},'deg',0,'Tbar',1,'Tmin',0.5,'Tmax',1);
                r=mvst_game_sos(s,g,d,'feas');
                tc.assertTrue(r.feas);
                y=r.P(0); k=r.Ku(0);
                tc.verifyLessThan(2*y*(-2+k)+1+k^2+y^2/4,0);
            end
        end

        function nonsymmetricTransition(tc)
            % x2(k+1)=w(k), x1(k+1)=2*x2(k). The induced gain is 2.
            s = struct('A0',[0 2;0 0],'Bu',zeros(2,1),'Bw',[0;1]);
            g = struct('Q',diag([1 0]),'Ru',1,'gamma',2.2);
            dt = struct('type','discrete');
            r = mvst_game_sos(s,g,dt,'feas');
            tc.assertTrue(r.feas);
            tc.verifyEmpty(r.Kw);
            tc.checkDiscrete(s,g,r);
            g.gamma = 1.8;
            tc.rejected(mvst_game_sos(s,g,dt,'feas'));
        end

        function noisyTransition(tc)
            % The output at k+2 is 2*w(k) times independent unit variance
            % noise at k+1. The energy gain remains 2.
            s = struct('A0',zeros(2),'Bu',zeros(2,1),'Bw',[0;1], ...
                'Ac',[0 2;0 0],'Bc',zeros(2,1));
            g = struct('Q',diag([1 0]),'Ru',1,'gamma',2.2);
            dt = struct('type','discrete');
            r = mvst_game_sos(s,g,dt,'feas');
            tc.assertTrue(r.feas);
            tc.verifyEmpty(r.Kw);
            tc.checkDiscrete(s,g,r);
            g.gamma = 1.8;
            tc.rejected(mvst_game_sos(s,g,dt,'feas'));
        end

        function controlNoise(tc)
            % min_k (1.2+k)^2+16*k^2 = 1.44*16/17 > 1.
            s = struct('A0',1.2,'Bu',1,'Bw',1,'Bc',4);
            g = struct('Q',1,'Ru',1,'gamma',10);
            dt = struct('type','discrete');
            tc.rejected(mvst_game_sos(s,g,dt,'feas'));
            s.Bc = 0.1;
            r = mvst_game_sos(s,g,dt,'feas');
            tc.assertTrue(r.feas);
            s.Ac = 0;
            tc.checkDiscrete(s,g,r);
        end

        function unsupportedChannels(tc)
            g = struct('Q',1,'Ru',1,'gamma',2);
            s = struct('A0',-1,'Bu',1,'Bw',1);
            run = @(d) mvst_game_sos(d,g,struct('type','arbitrary'),'feas');
            for key = {'Dwc','Bwc','Bdf','Bd','Jw','S','CJ'}
                d = s; d.(key{1}) = 1;
                tc.verifyError(@() run(d),'mvst:game_sos:unsupported');
            end
            d = s; d.Ac = zeros(1,1,2); d.Bc = 1;
            tc.verifyError(@() run(d),'mvst:game_sos:data');
            d = s; d.Jf = 1; d.lamf = -1;
            tc.verifyError(@() run(d),'mvst:game_sos:rates');
            d = s; d.J = 0;
            tc.verifyError(@() mvst_game_sos(d,g,struct('type','discrete'),'feas'), ...
                'mvst:game_sos:unsupported');
            g.Q = -1;
            tc.verifyError(@() mvst_game_sos(s,g),'mvst:game_sos:weights');
        end

        function minimumClock(tc)
            s = struct('A0',-2,'Bu',1,'Bw',1,'J',0.6,'BJ',1, ...
                'Jf',0.8,'BJf',1,'lamf',0.5);
            g = struct('Q',1,'Ru',1,'gamma',2);
            d = struct('type','minimum','Tbar',0.7,'deg',2);
            r = mvst_game_sos(s,g,d,'feas');
            tc.assertTrue(r.feas);
            tc.verifyEmpty(r.Kf);
            for name = {'P','Ku','Kw','Kffun','KJfun'}
                f = r.(name{1});
                tc.verifyEqual(f(3),f(d.Tbar),'AbsTol',1e-10);
            end
            tc.verifyEqual(r.KJ,r.KJfun(d.Tbar),'AbsTol',1e-10);
            p = r.P(3); k = r.Ku(3); jf = s.Jf+s.BJf*r.Kffun(3);
            lhs = 2*p*(s.A0+s.Bu*k)+g.Q+k'*g.Ru*k+ ...
                s.lamf*(jf'*p*jf-p)+(p*s.Bw/g.gamma)^2;
            tc.verifyLessThan(lhs,0);
        end

        function rangeClock(tc)
            s = struct('A0',-2,'Bu',1,'Bw',1,'J',1.2,'BJ',0.8, ...
                'Jf',1.1,'BJf',0.7,'lamf',0.5);
            g = struct('Q',1,'Ru',1,'gamma',2);
            d = struct('type','range','Tmin',0.4,'Tmax',1.4,'deg',2);
            r = mvst_game_sos(s,g,d,'feas');
            tc.assertTrue(r.feas);
            tc.verifyEmpty(r.KJ); tc.verifyEmpty(r.Kf);
            for t = [d.Tmin 0.9 d.Tmax]
                th = t/d.Tmax;
                y = tc.polyValue(r.info.Y,th);
                tc.verifyEqual(r.KJfun(t),tc.polyValue(r.info.WJ,th)/y,'AbsTol',1e-9);
                tc.verifyEqual(r.Kffun(t),tc.polyValue(r.info.Wf,th)/y,'AbsTol',1e-9);
                j = s.J+s.BJ*r.KJfun(t);
                tc.verifyLessThan(j'*r.P(0)*j-r.P(t),0);
            end
        end

        function constantGains(tc)
            s = struct('A0',-2,'Bu',1,'Bw',1,'J',0.7,'BJ',1, ...
                'Jf',cat(3,10,0.8),'BJf',cat(3,0,1),'lamf',[0;0.5]);
            g = struct('Q',1,'Ru',1,'gamma',2);
            r = mvst_game_sos(s,g,struct('type','arbitrary'),'feas');
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.KJ,r.KJfun(0.7),'AbsTol',1e-10);
            tc.verifyEqual(r.Kf,r.Kffun(0.7),'AbsTol',1e-10);
            tc.verifyEqual(r.Kw(0),s.Bw'*r.P(0)/g.gamma^2,'AbsTol',1e-10);
        end
    end
    methods (Access=private)
        function checkDiscrete(tc,s,g,r)
            p = r.P(0); k = r.Ku(0);
            tc.verifyGreaterThan(min(eig(p)),0);
            f = [s.A0+s.Bu*k s.Bw];
            h = f'*p*f+blkdiag(g.Q+k'*g.Ru*k-p,-g.gamma^2);
            if isfield(s,'Ac')
                v = [s.Ac+s.Bc*k zeros(size(s.Bw))];
                h = h+v'*p*v;
            end
            tc.verifyLessThan(max(eig((h+h')/2)),0);
        end
        function rejected(tc,r)
            tc.verifyFalse(r.feas);
            tc.verifyTrue(isnan(r.gamma) && isnan(r.gammastar));
            for name = {'P','Ku','Kw','KJ','Kf','Kffun','KJfun'}
                tc.verifyEmpty(r.(name{1}));
            end
        end
        function y = polyValue(~,p,t)
            if isnumeric(p), y = p; return; end
            y = sum(full(p.coefficient(:)).*t.^full(sum(p.degmat,2)));
        end
    end
end
