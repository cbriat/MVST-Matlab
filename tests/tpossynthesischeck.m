classdef tpossynthesischeck < matlab.unittest.TestCase
%TPOSSYNTHESISCHECK  Positive outputs and disturbance dimensions.
    methods (TestClassSetup)
        function requireSolver(tc)
            tc.assumeTrue(exist('sosprogram','file')==2 && exist('sedumi','file')>0);
        end
    end
    methods (Test)
        function outputPositivity(tc)
            % The first output has unit feedthrough. Setting both gains
            % to zero attains the lower bound for every dwell-time.
            s = struct('A',-1,'Bc',0,'J',0,'Bd',0,'Ec',1,'Ed',1, ...
                'Cc',[0;0],'Dc',[1;0],'Fc',[1;0.5], ...
                'Cd',[0;0],'Dd',[1;0],'Fd',[1;0.5]);
            for family = {'constant','min','range'}
                o = struct('class','impulsive','norm','Linf','dwell',family{1}, ...
                          'Tbar',1,'Tmin',0.5,'Tmax',1,'deg',2);
                r = mvst_pos_stabilize(s,o);
                tc.assertTrue(r.feas && r.info.certified);
                tc.verifyEqual(r.gamma,1,'AbsTol',1e-6);
                for t = linspace(0,1,11)
                    tc.verifyGreaterThanOrEqual(s.Cc+s.Dc*r.K(t),-1e-6);
                end
                if strcmp(family{1},'range')
                    for t = linspace(0.5,1,11)
                        tc.verifyGreaterThanOrEqual(s.Cd+s.Dd*r.Kd(t),-1e-6);
                    end
                else
                    tc.verifyGreaterThanOrEqual(s.Cd+s.Dd*r.Kd,-1e-6);
                end
                if strcmp(family{1},'min')
                    tc.verifyEqual(r.K(2),r.K(o.Tmin));
                    tc.verifyEqual(r.lambda(2),r.lambda(o.Tmin));
                end
            end
        end
        function matrixOutput(tc)
            % Kc(1) >= 0 follows from positivity of the second state.
            % The contribution of x1 cannot be canceled by a negative
            % coefficient multiplying x2. The same applies at a jump.
            s = struct('A',-eye(2),'Bc',[0;1],'J',diag([0 0.5]),'Bd',[0;1], ...
                'Ec',[1;1],'Ed',[1;0.5],'Cc',[1 0],'Cd',[1 0],'Dc',1,'Dd',1);
            o = struct('norm','Linf','dwell','min','Tmin',1);
            r = mvst_pos_stabilize_sos(s,o);
            tc.assertTrue(r.feas && r.info.certified);
            tc.verifyEqual(r.gamma,1,'AbsTol',1e-5);
            for t = linspace(0,1,11)
                tc.verifyGreaterThanOrEqual(s.Cc+s.Dc*r.Kc(t),-1e-5);
            end
            tc.verifyGreaterThanOrEqual(s.Cd+s.Dd*r.Kd,-1e-5);
        end
        function flowDisturbance(tc)
            % The constant state bound 3 is approached on long intervals.
            s = struct('A',-1,'Bc',0,'J',0,'Ec',[1 2],'Ed',1,'Cc',1,'Fc',[1 2]);
            r = mvst_pos_stabilize_sos(s,struct('norm','Linf','dwell','min','Tmin',1));
            tc.assertTrue(r.feas && r.info.certified);
            tc.verifyEqual(r.gamma,6,'AbsTol',1e-5);
        end
        function jumpDisturbance(tc)
            % A jump produces state 6. Nonnegative inputs cannot increase
            % it along the flow and the direct flow term adds 0.5.
            s = struct('A',-1,'Bc',0,'J',0,'Ec',1,'Ed',[1 2 3],'Cc',1, ...
                        'Fc',0.5,'Cd',0,'Fd',[1 2 4]);
            r = mvst_pos_stabilize_sos(s,struct('norm','Linf','dwell','min','Tmin',1));
            tc.assertTrue(r.feas && r.info.certified);
            tc.verifyEqual(r.gamma,7,'AbsTol',1e-5);
            s.Fd = [0 0 0];
            r = mvst_pos_stabilize_sos(s,struct('norm','Linf','dwell','min','Tmin',1));
            tc.assertTrue(r.feas && r.info.certified);
            tc.verifyEqual(r.gamma,6.5,'AbsTol',1e-5);
        end
        function rejectedData(tc)
            s = struct('A',-1,'Bc',0,'J',0,'Ec',1,'Ed',1,'Cc',1);
            o = struct('norm','Linf','dwell','min','Tmin',1);
            for name = {'Fc','Fd','Dc','Dd'}
                a = s;
                a.(name{1}) = [1 2];
                tc.verifyError(@() mvst_pos_stabilize_sos(a,o),'mvst:pos:gaindata');
            end
            a = rmfield(s,'Ed');
            a.Fd = [1 2];
            r = mvst_pos_stabilize_sos(a,o);
            tc.assertTrue(r.feas && r.info.certified);
            tc.verifyEqual(r.gamma,4,'AbsTol',1e-5);
            a.Bc = [1;1];
            tc.verifyError(@() mvst_pos_stabilize_sos(a,o),'mvst:pos:gaindata');
            s.Ed = -1;
            tc.verifyError(@() mvst_pos_stabilize_sos(s,o),'mvst:pos:gaindata');
        end
        function infeasible(tc)
            % The minimum dwell-time inequality would require lambda+1 <= 0.
            s = struct('A',1,'Bc',0,'J',0,'Ec',1,'Ed',1,'Cc',1);
            r = mvst_pos_stabilize_sos(s,struct('norm','Linf','dwell','min','Tmin',1));
            tc.verifyFalse(r.feas);
            tc.verifyFalse(r.info.certified);
            tc.verifyEmpty(r.gamma);
            tc.verifyEmpty(r.Kc);
            tc.verifyEmpty(r.Kd);
            tc.verifyEmpty(r.lambda);
        end
    end
end
