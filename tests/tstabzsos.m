classdef tstabzsos < matlab.unittest.TestCase
%TSTABZSOS  Regression tests for the generic stabilization LMIs.
    methods (TestClassSetup)
        function requireSolver(tc)
            tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')>0, ...
                'Run mvst_setup with SOSTOOLS and SeDuMi.');
        end
    end
    methods (Test)
        function deterministicFlow(tc)
            % The first component grows under every feedback.
            s = struct('A0',diag([1 -1 -1]),'B0',[0;0;1]);
            d = struct('type','arbitrary');
            r = mvst_stabz_sos(s,d);
            tc.verifyFalse(r.feas);
            s.A0(1,1) = -1;
            r = mvst_stabz_sos(s,d);
            tc.assertTrue(r.feas);
            tc.verifyLessThan(max(real(eig(s.A0+s.B0*r.Kfun(0)))),0);
        end
        function inputNoiseOnly(tc)
            % (2+K)^2+K^2 >= 2, even with optimal K.
            s = struct('A0',2,'B0',1,'Bc',1);
            d = struct('type','discrete');
            r = mvst_stabz_sos(s,d);
            tc.verifyFalse(r.feas);
            s.Ac = 0;
            explicit = mvst_stabz_sos(s,d);
            tc.verifyFalse(explicit.feas);
            s = struct('A0',1,'B0',1,'Bc',1);
            r = mvst_stabz_sos(s,d);
            tc.assertTrue(r.feas);
            K = r.Kfun(0);
            tc.verifyLessThan((1+K)^2+K^2,1);
        end
        function missingReset(tc)
            % Without an actual reset the timer still returns to zero.
            for d = {struct('type','periodic','Tbar',1), ...
                     struct('type','range','Tmin',0.4,'Tmax',1)}
                s = struct('A0',0.5,'B0',0,'Ac',0.1);
                r = mvst_stabz_sos(s,d{1});
                tc.verifyFalse(r.feas);
                s.J = 1;
                explicit = mvst_stabz_sos(s,d{1});
                tc.verifyFalse(explicit.feas);
                s.J = 0.2;
                tc.verifyTrue(mvst_stabz_sos(s,d{1}).feas);
                s = struct('A0',-1,'B0',0);
                tc.verifyTrue(mvst_stabz_sos(s,d{1}).feas);
            end
        end
        function inactivePoisson(tc)
            d = struct('type','arbitrary');
            s = struct('A0',-1,'B0',0,'Ac',0.1,'Jf',1,'lamf',0);
            tc.verifyTrue(mvst_stabz_sos(s,d).feas);
            % The second channel alone gives -2 + lambda*(4-1).
            s = struct('A0',-1,'B0',0,'Jf',cat(3,99,2),'lamf',[0;0.5]);
            tc.verifyTrue(mvst_stabz_sos(s,d).feas);
            s.lamf = [0 1];
            tc.verifyFalse(mvst_stabz_sos(s,d).feas);
        end
        function stateNoiseAbsent(tc)
            s = struct('A0',0.5,'Bc',cat(3,2,3));
            r = mvst_stabz_sos(s,struct('type','discrete'));
            tc.assertTrue(r.feas);
            tc.verifyLessThan(0.25+13*r.Kfun(0)^2,1);
        end
        function onlyActiveResetStabilizes(tc)
            s = struct('A0',0.25,'B0',0,'Jf',cat(3,100,0),'lamf',[0 1]);
            tc.verifyTrue(mvst_stabz_sos(s,struct('type','arbitrary')).feas);
            s.lamf = [0 0];
            tc.verifyFalse(mvst_stabz_sos(s,struct('type','arbitrary')).feas);
        end
        function strictDecrease(tc)
            % No scheduled jump can supply the missing strict margin.
            s = struct('A0',0,'B0',0);
            d = struct('type','arbitrary','persist','jumping');
            tc.verifyFalse(mvst_stabz_sos(s,d).feas);
            s.A0 = 1;
            d.type = 'discrete';
            tc.verifyFalse(mvst_stabz_sos(s,d).feas);
        end
        function unknownType(tc)
            s = struct('A0',1,'B0',0);
            tc.verifyError(@() mvst_stabz_sos(s,struct('type','periodci')),'mvst:stabz:type');
        end
        function noInput(tc)
            s = struct('A0',-1);
            for d = {struct('type','arbitrary'),struct('type','periodic','Tbar',1)}
                r = mvst_stabz_sos(s,d{1});
                tc.assertTrue(r.feas);
                tc.verifySize(r.Kfun(0),[0 1]);
            end
        end
        function longPeriod(tc)
            % The second moment is multiplied by exp(2)/4 each period.
            s = struct('A0',1e-9,'B0',0,'J',0.5);
            d = struct('type','periodic','Tbar',1e9,'deg',0,'persist','jumping');
            r = mvst_stabz_sos(s,d);
            tc.verifyFalse(r.feas);
            tc.verifyEmpty(r.Kfun);
        end
        function growthRates(tc)
            s = struct('A0',2,'B0',0);
            d = struct('type','discrete','rho',5);
            tc.verifyError(@() mvst_stabz_sos(s,d),'mvst:stabz:rate');
            d = struct('type','arbitrary','alpha',-5);
            tc.verifyError(@() mvst_stabz_sos(s,d),'mvst:stabz:rate');
        end
        function persistentJumping(tc)
            s = struct('A0',0,'B0',0,'Ac',0,'J',0.5);
            d = struct('type','periodic','Tbar',1,'persist','jumping');
            tc.verifyTrue(mvst_stabz_sos(s,d).feas);
            s.J = 1;
            tc.verifyFalse(mvst_stabz_sos(s,d).feas);
        end
        function rangeGains(tc)
            s = struct('A0',[-1 0.2;0 -1],'B0',[1;0], ...
                'J',0.6*eye(2),'BJ',[0;1],'Jf',0.7*eye(2), ...
                'BJf',[1;0],'lamf',0.4);
            d = struct('type','range','Tmin',0.2,'Tmax',0.7);
            r = mvst_stabilize(s,struct('class','impulsive','dwell',d));
            tc.assertTrue(r.feas);
            tc.verifyEmpty(r.KJ);
            tc.verifyEmpty(r.Kf);
            pvar th
            for t = [0 0.2 0.4 0.7]
                z = t/d.Tmax;
                Y = double(subs(r.info.Y,th,z));
                Uf = double(subs(r.info.Uf,th,z));
                tc.verifyEqual(r.Kffun(t)*Y,Uf,'AbsTol',1e-9);
                if t >= d.Tmin
                    UJ = double(subs(r.info.UJ,th,z));
                    tc.verifyEqual(r.KJfun(t)*Y,UJ,'AbsTol',1e-9);
                end
            end
            tc.verifyError(@()r.KJfun(0.1),'mvst:stabz:timer');
            tc.verifyError(@()r.Kffun(0.8),'mvst:stabz:timer');
            tc.verifyError(@()r.Kffun(NaN),'mvst:stabz:timer');
        end
        function frozenAndPeriodic(tc)
            s = struct('A0',-1,'B0',1,'J',0.5,'BJ',1, ...
                'Jf',0.6,'BJf',1,'lamf',0.5);
            pvar th
            for typ = {'minimum','periodic'}
                d = struct('type',typ{1},'Tbar',0.6);
                r = mvst_stabz_sos(s,d);
                tc.assertTrue(r.feas);
                tc.verifyEmpty(r.Kf);
                Y = double(subs(r.info.Y,th,1));
                tc.verifyEqual(r.KJ*Y,double(subs(r.info.UJ,th,1)),'AbsTol',1e-9);
                tc.verifyEqual(r.KJfun(0.6),r.KJ);
                tc.verifyError(@()r.KJfun(0.5),'mvst:stabz:timer');
                for t = [0 0.3 0.6]
                    y = double(subs(r.info.Y,th,t/0.6));
                    u = double(subs(r.info.Uf,th,t/0.6));
                    tc.verifyEqual(r.Kffun(t)*y,u,'AbsTol',1e-9);
                end
                if strcmp(d.type,'minimum')
                    tc.verifyEqual(r.Kffun(3),r.Kffun(0.6));
                    tc.verifyEqual(r.KJfun(3),r.KJ);
                else
                    tc.verifyError(@()r.KJfun(3),'mvst:stabz:timer');
                end
            end
        end
        function constantJumpGains(tc)
            s = struct('A0',-1,'B0',1,'J',0.5,'BJ',1, ...
                'Jf',0.6,'BJf',1,'lamf',0.5);
            for d = {struct('type','arbitrary'), ...
                     struct('type','range','Tmin',0.2,'Tmax',0.7,'deg',0)}
                r = mvst_stabz_sos(s,d{1});
                tc.assertTrue(r.feas);
                tc.verifySize(r.Kf,[1 1]);
                tc.verifySize(r.KJ,[1 1]);
                tc.verifyEqual(r.Kffun(0.4),r.Kf);
                tc.verifyEqual(r.KJfun(0.4),r.KJ);
            end
        end
        function elapsedTimeRoundoff(tc)
            s = struct('A0',-1,'B0',1,'J',0.5,'BJ',1);
            for d = {struct('type','periodic','Tbar',0.1), ...
                     struct('type','range','Tmin',0.1,'Tmax',0.1)}
                r = mvst_stabz_sos(s,d{1});
                tc.assertTrue(r.feas);
                tc.verifySize(r.KJ,[1 1]);
                tc.verifyEqual(r.KJfun(0.3-0.2),r.KJ);
                tc.verifyEqual(r.KJfun(0.4-0.3),r.KJ);
                tc.verifyError(@()r.KJfun(0.1001),'mvst:stabz:timer');
            end
        end
        function unavailableJumpGains(tc)
            s = struct('A0',1,'B0',0,'J',1,'Jf',1,'lamf',1);
            r = mvst_stabz_sos(s,struct('type','periodic','Tbar',1));
            tc.verifyFalse(r.feas);
            tc.verifyEmpty(r.KJfun);
            tc.verifyEmpty(r.Kffun);
            tc.verifyEmpty(r.KJ);
            tc.verifyEmpty(r.Kf);
            s = struct('A0',-1);
            r = mvst_stabz_sos(s,struct('type','periodic','Tbar',1));
            tc.assertTrue(r.feas);
            tc.verifySize(r.KJfun(1),[0 1]);
            tc.verifyEmpty(r.Kffun);
            s = struct('A0',-1,'B0',0,'Jf',2,'BJf',1,'lamf',0);
            r = mvst_stabz_sos(s,struct('type','arbitrary'));
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.Kffun(0),0);
            tc.verifyEmpty(r.KJfun);
        end
        function solverDiagnostics(tc)
            opts = mockSolution(tc);
            s = struct('A0',-1,'B0',1);
            d = struct('type','arbitrary');
            r = mvst_stabz_sos(s,d,opts);
            tc.assertTrue(r.feas && r.verified);
            tc.verifyEqual(r.status,'verified');
            for field = {'pinf','dinf','numerr'}
                bad = opts;
                bad.nosdp.flags.(field{1}) = 1;
                failed(tc,mvst_stabz_sos(s,d,bad),'solver');
                bad.nosdp.flags = rmfield(bad.nosdp.flags,field{1});
                failed(tc,mvst_stabz_sos(s,d,bad),'solver');
            end
            bad = opts;
            bad.nosdp.flags.numerr = 2;
            failed(tc,mvst_stabz_sos(s,d,bad),'solver');
            r = mvst_stabilize(s,struct('class','dt','nosdp',bad.nosdp));
            tc.verifyEmpty(r.K);
            failed(tc,r,'solver');
            md = mvst_mode(0.5,1,1,1);
            r = mvst_stabilize(mvst_system({md,md},'P',eye(2)),bad);
            tc.verifyFalse(r.verified || r.feas);
            tc.verifyEqual(r.status,'solver');
            tc.verifyEmpty(r.K);
            for x = {[0.1 NaN 0],[0.1 0.5 Inf]}
                opts.nosdp.x = x{1};
                failed(tc,mvst_stabz_sos(s,d,opts),'solution');
            end
            opts.nosdp.x = [0 0.5 0];
            failed(tc,mvst_stabz_sos(s,d,opts),'slack');
        end
        function invalidCertificate(tc)
            opts = mockSolution(tc);
            s = struct('A0',-1,'B0',1);
            d = struct('type','arbitrary');
            % Positive slack with singular Y, Y > I or a failed flow LMI.
            for x = {[0.1 0 -1],[0.1 2 0],[0.1 0.5 1]}
                opts.nosdp.x = x{1};
                failed(tc,mvst_stabz_sos(s,d,opts),'verification');
            end
            opts.nosdp.x = [0.1 0.5 0];
            failed(tc,mvst_stabz_sos(s,struct('type','discrete'),opts),'verification');
            s.J = 2; s.BJ = 1;
            failed(tc,mvst_stabz_sos(s,d,opts),'verification');
        end
        function timerCertificate(tc)
            opts = mockSolution(tc);
            s = struct('A0',-1,'B0',1,'J',0,'BJ',1);
            d = struct('type','range','Tmin',0.1,'Tmax',1,'deg',2);
            % Y = 0.5, U = 0, UJ = 3*th*(1-th). The tests at 0 and 1 pass,
            % but the reset at th = 0.5 expands the state.
            opts.nosdp.x = [0.01 0 0 0.5 0 0 0 0 3 -3];
            failed(tc,mvst_stabz_sos(s,d,opts),'verification');
            d.Tmin = 0.9;
            tc.verifyTrue(mvst_stabz_sos(s,d,opts).verified);
            d.Tmin = 0.1;
            opts.nosdp.x(9:10) = [1.8 -1.8];
            r = mvst_stabz_sos(s,d,opts);
            tc.assertTrue(r.verified);
            tc.verifyEqual(r.KJfun(0.5),0.9,'AbsTol',1e-12);
            % The same interior violation in the flow control.
            opts.nosdp.x = [0.01 0 0 0.5 0 3 -3 0 0 0];
            failed(tc,mvst_stabz_sos(s,d,opts),'verification');
            % Y = 0.2 + 0.5*th allows growth until the timer freezes.
            s.A0 = 0.1;
            opts.nosdp.x = [0.01 0 0.5 0.2 0 0 0 0 0 0];
            d = struct('type','periodic','Tbar',1,'deg',2);
            tc.verifyTrue(mvst_stabz_sos(s,d,opts).verified);
            d.type = 'minimum';
            failed(tc,mvst_stabz_sos(s,d,opts),'verification');
        end
        function invalidChannels(tc)
            d = struct('type','arbitrary');
            s = struct('A0',-1,'B0',1,'Ac',cat(3,1,2),'Bc',1);
            tc.verifyError(@() mvst_stabz_sos(s,d),'mvst:stabz:channels');
            s = struct('A0',-1,'B0',1,'Jf',cat(3,1,2),'BJf',1);
            tc.verifyError(@() mvst_stabz_sos(s,d),'mvst:stabz:channels');
            s = struct('A0',-1,'B0',1,'J',cat(3,1,2),'BJ',1);
            tc.verifyError(@() mvst_stabz_sos(s,d),'mvst:stabz:channels');
            for rates = {-1,Inf,NaN,[0 1],1i}
                s = struct('A0',-1,'B0',1,'Jf',1,'lamf',rates{1});
                tc.verifyError(@() mvst_stabz_sos(s,d),'mvst:stabz:rates');
            end
        end
    end
end

function opts = mockSolution(tc)
% Supply known decisions for the scalar programs while retaining the
% actual SOS constraints, polynomial extraction and gain recovery.
tc.applyFixture(matlab.unittest.fixtures.PathFixture(fileparts(which('mvst_stabz_sos'))));
tc.applyFixture(matlab.unittest.fixtures.WorkingFolderFixture);
fid = fopen('mvst_sossolve.m','wt');
tc.assertGreaterThan(fid,0);
fprintf(fid,'%s\n','function [p,info] = mvst_sossolve(p,o)', ...
    'info = o.nosdp.flags;', ...
    'x = o.nosdp.x;', ...
    'p.solinfo.RRx = zeros(numel(p.decvartable),1);', ...
    'p.solinfo.RRx(1:numel(x)) = x(:);', ...
    'end');
fclose(fid);
rehash
tc.assertEqual(which('mvst_sossolve'),fullfile(pwd,'mvst_sossolve.m'));
opts.nosdp.flags = struct('pinf',0,'dinf',0,'numerr',0);
opts.nosdp.x = [0.1 0.5 0];
end

function failed(tc,r,status)
tc.verifyFalse(r.feas || r.verified);
tc.verifyEqual(r.status,status);
tc.verifyEqual({r.Kfun,r.Kffun,r.KJfun,r.Kf,r.KJ},{[],[],[],[],[]});
end
