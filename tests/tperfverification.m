classdef tperfverification < matlab.unittest.TestCase
    % Numerical and analytical checks for the performance bounds in Chapter 11.
    methods (TestClassSetup)
        function paths(tc)
            import matlab.unittest.fixtures.PathFixture
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(PathFixture(root));
            tc.applyFixture(PathFixture(fullfile(root,'lib')));
        end
    end

    methods (Test)
        function periodicJumpOutput(tc)
            % The identity reset gives a limiting variance of 1/2.
            s = struct('A',-1,'Bw',1,'C',1,'J',1,'Tbar',1,'Cd',2);
            peak = mvst_perf(s,'peak');
            e2p = mvst_perf(s,'e2p');
            h2 = mvst_perf(s,'h2');
            tc.verifyEqual([peak.gamma e2p.gamma h2.gamma^2], ...
                [2 sqrt(2) 5/2],'AbsTol',1e-8);
            s.Cd = 0;
            flow = mvst_perf(s,'peak');
            tc.verifyEqual([flow.gamma flow.H2sq],[1/2 1/2],'AbsTol',1e-8);
        end

        function preJumpPower(tc)
            % Pi(tau) = tau. The jump contributes 10 before the reset
            % and the flow integral is 2. Divide their sum by the period.
            s = struct('A',0,'Bw',1,'C',1,'J',0,'Tbar',2,'Cd',[2;1]);
            peak = mvst_perf(s,'peak');
            tc.verifyEqual([peak.gamma peak.H2sq],[10 6],'AbsTol',1e-8);
        end

        function rankTwoJumpOutput(tc)
            % The pre-jump covariance diag([2 8]) has largest eigenvalue
            % 8 and trace 10. Only the jump contributes to the mean power.
            s = struct('A',zeros(2),'J',zeros(2),'Tbar',2, ...
                'Bw',diag([1 2]),'C',zeros(1,2));
            r = mvst_perf(s,'peak',struct('CJ',eye(2)));
            tc.verifyEqual([r.gamma r.e2psq r.e2psqLower], ...
                [8 8 8],'AbsTol',1e-10);
            tc.verifyEqual([r.p2psq r.p2psqLower r.H2sq], ...
                [10 10 5],'AbsTol',1e-10);
            tc.verifyTrue(r.peakConverged);
        end

        function jumpOutputConversion(tc)
            s = mvst.System.impulsive(-1,0,1,'Bw',1,'C',1,'CJ',2);
            o = struct('Tbar',1);
            direct = mvst_perf(s,'peak',o);
            method = s.perf('h2',o);
            byOption = mvst_perf(struct('A',-1,'Bw',1,'C',1,'J',1), ...
                'e2p',struct('Tbar',1,'Cd',2));
            tc.verifyEqual([direct.gamma method.gamma^2 byOption.gamma], ...
                [2 5/2 sqrt(2)],'AbsTol',1e-8);
        end

        function jumpOutputFromStruct(tc)
            o = struct('Tbar',1);
            for key = {'A','A0'}
                data = struct(key{1},-1,'C',1,'Bw',1,'J',1,'Tbar',1,'Cd',2);
                s = mvst.System.fromstruct(data);
                direct = mvst_perf(s,'peak',o);
                method = s.perf('peak',o);
                converted = mvst_perf(s.rich(),'peak');
                restored = mvst.System.fromstruct(s.rich());
                twice = restored.perf('peak');
                tc.verifyEqual([direct.gamma method.gamma converted.gamma twice.gamma], ...
                    [2 2 2 2],'AbsTol',1e-8);
            end
        end

        function unsupportedMultipleModes(tc)
            % Selecting only the first, stable mode would give a finite peak.
            data = struct('A0',reshape([-1 1],1,1,2),'C',1,'Bw',1);
            s = mvst.System.fromstruct(data);
            o = struct('dwell','min','Tmin',1,'lamgrid',1,'nugrid',0);
            id = 'mvst:perf:unsupported';
            tc.verifyError(@() mvst_perf(s,'peak'),id);
            tc.verifyError(@() s.perf('peak'),id);
            for m = {'peak','p2p'}
                tc.verifyError(@() mvst_perf(s,m{1},o),id);
                tc.verifyError(@() s.perf(m{1},o),id);
            end
        end

        function unsupportedPoisson(tc)
            % With a reset to twice the state at rate one, Pi' = Pi+1.
            s = struct('A',-1,'C',1,'Bw',1,'J',1,'Jf',2,'lamf',1);
            o = struct('dwell','min','Tmin',1);
            id = 'mvst:perf:unsupported';
            model = mvst.System.fromstruct(s);
            for m = {'peak','e2p','h2','p2p','peakfull'}
                tc.verifyError(@() mvst_perf(s,m{1},o),id);
                tc.verifyError(@() model.perf(m{1},o),id);
            end
            tc.verifyError(@() mvst_perf(s,'peak',struct('Tbar',1)),id);
            s.Jf = 0;
            tc.verifyError(@() mvst_perf(s,'h2',o),id);
        end

        function unsupportedFlowChannels(tc)
            o = struct('dwell','min','Tmin',1,'lamgrid',1,'nugrid',0);
            id = 'mvst:perf:unsupported';
            for key = {'Dw','Dwc','Ac'}
                s = struct('A',-1,'C',1,'Bw',1,'J',1,key{1},2);
                tc.verifyError(@() mvst_perf(s,'peak',struct('Tbar',1)),id);
                tc.verifyError(@() mvst_perf(s,'peak',o),id);
                tc.verifyError(@() mvst_perf(s,'p2p',o),id);
            end
        end

        function dwellTimeJumpOutput(tc)
            requireSolver(tc);
            s = struct('A',-1,'Bw',1,'C',1,'J',1,'Cd',2);
            for family = {'min','range'}
                o = struct('dwell',family{1},'Tmin',1,'Tmax',2,'deg',2,'solver','sedumi');
                peak = mvst_perf(s,'peak',o);
                e2p = mvst_perf(s,'e2p',o);
                tc.verifyEqual([peak.gamma e2p.gamma],[2 sqrt(2)],'AbsTol',1e-5);
            end
        end

        function infeasibleProblems(tc)
            requireSolver(tc);
            % At the frozen timer value, both inequalities require 2P+1 <= 0.
            s = struct('A',1,'Bw',1,'C',1,'J',1);
            o = struct('dwell','min','Tmin',1,'deg',2,'solver','sedumi');
            for m = {'peak','e2p','h2'}
                tc.verifyError(@() mvst_perf(s,m{1},o),'mvst:perf:infeasible');
            end
        end

        function infeasibleSmallChannels(tc)
            requireSolver(tc);
            % Both frozen inequalities still require 2P + 1e-8 <= 0
            % for P >= 0 before the input and output are rescaled.
            s = struct('A',1,'Bw',1e-4,'C',1,'J',1);
            o = struct('dwell','min','Tmin',1,'deg',2,'solver','sedumi');
            tc.verifyError(@() mvst_perf(s,'peak',o),'mvst:perf:infeasible');
            s.Bw = 1;
            s.C = 1e-4;
            tc.verifyError(@() mvst_perf(s,'h2',o),'mvst:perf:infeasible');
        end

        function failedSolveAndInvalidCertificate(tc)
            requireSolver(tc);
            installSolverStub(tc);
            s = struct('A',-1,'Bw',1,'C',1,'J',1);
            o = struct('dwell','min','Tmin',1,'deg',2,'solver','sedumi');
            for m = {'peak','h2'}
                % A numerical failure must override even a plausible answer.
                o.nosdp = struct('numerr',2,'value',1/2);
                tc.verifyError(@() mvst_perf(s,m{1},o),'mvst:perf:numerical');
                % A nominal success with a positive objective and a zero
                % polynomial violates both the flow and frozen inequalities.
                o.nosdp = struct('numerr',0,'value',0);
                tc.verifyError(@() mvst_perf(s,m{1},o),'mvst:perf:numerical');
            end
        end

        function rangeCostBudget(tc)
            requireSolver(tc);
            s = struct('A',-1/2,'Bw',1,'C',1,'J',0);
            o = struct('dwell','range','Tmin',1/2,'Tmax',1,'deg',7,'solver','sedumi');
            r = mvst_perf(s,'h2',o);
            % The admissible period 1 has squared cost exp(-1). The range
            % budget is stronger. Q(t) >= 1-exp(t-1) follows by integration
            % from Q(1) >= 0. Average on [0,1/2] for the lower bound.
            tc.verifyGreaterThanOrEqual(r.gamma^2,exp(-1));
            lower = 1-2*(exp(-1/2)-exp(-1));
            % Truncating exp(t-1) after degree seven gives a feasible
            % decreasing polynomial for Q with this half-interval average.
            upper = 2697647/5160960;
            tc.verifyGreaterThanOrEqual(r.gamma^2,lower-1e-6);
            tc.verifyLessThanOrEqual(r.gamma^2,upper+1e-5);
        end

        function lowerBoundWithResets(tc)
            requireSolver(tc);
            % A constant unit input on a unit interval gives the exact
            % supremum 1-exp(-1), below the static gain of the flow.
            s = struct('A',-1,'Bw',1,'C',1,'J',0);
            o = struct('dwell','range','Tmin',1/2,'Tmax',1, ...
                'lamgrid',1,'nugrid',1/2,'solver','sedumi');
            r = mvst_perf(s,'p2p',o);
            tc.verifyEmpty(r.gammaLB);
            tc.verifyGreaterThanOrEqual(r.gamma,1-exp(-1));
        end

        function squaredFullBlockLevel(tc)
            requireSolver(tc);
            s = struct('A',-1,'Bw',1,'C',1/2);
            o = struct('lamgrid',1,'solver','sedumi');
            r = mvst_perf(s,'peakfull',o);
            tc.verifyEqual(r.gammaLB,1/4,'AbsTol',1e-12);
            tc.verifyGreaterThanOrEqual(r.gamma,1/4-1e-9);
            tc.verifyEqual(r.gamma,1/4,'AbsTol',1e-3);
        end

        function timerJumpOutputOverRange(tc)
            requireSolver(tc);
            s = struct('A',-eye(2),'Bw',[1;0],'C',[0.1 0], ...
                'J',[0 0;1 0],'Cd',[0 1]);
            o = struct('dwell','range','Tmin',0.1,'Tmax',3,'deg',2,'timer',true, ...
                'lamgrid',1,'lamtimer',1,'nugrid',0.1,'solver','sedumi');
            r = mvst_perf(s,'p2p',o);
            % Input 1 until the first jump at 3, then 0. The second jump
            % at 3.1 observes the state after only 0.1 units of decay.
            tc.verifyGreaterThanOrEqual(r.gamma,(1-exp(-3))*exp(-0.1));
            % P = diag(1,0.9), lambda = 1 and nu = 0.1 suffice.
            tc.verifyLessThanOrEqual(r.gamma,1/sqrt(0.9)+1e-3);
        end

        function convertedJumpInput(tc)
            for key = {'A','A0'}
                sys = mvst.System.fromstruct(struct(key{1},-1,'C',1,'Bw',1,'J',0,'F',2));
                o = struct('dwell','min','Tmin',1);
                tc.verifyError(@() sys.perf('p2p',o),'mvst:perf:jumpInput');
                tc.verifyError(@() mvst_perf(sys.rich(),'peak',o),'mvst:perf:jumpInput');
                converted = mvst.System.fromstruct(sys.rich());
                tc.verifyError(@() converted.perf('peak',o),'mvst:perf:jumpInput');
                data = sys.rich();
                data.F = 0;
                converted = mvst.System.fromstruct(data);
                tc.verifyError(@() converted.perf('peak',o),'mvst:perf:jumpInput');
                tc.verifyError(@() mvst_perf(sys,'peak',o),'mvst:perf:jumpInput');
            end
        end

        function unsupportedJumpInput(tc)
            requireSolver(tc);
            s = struct('A',-1,'Bw',1,'C',1,'J',0);
            o = struct('dwell','min','Tmin',1,'timer',true,'F',2, ...
                'lamgrid',1,'nugrid',0,'solver','sedumi');
            tc.verifyError(@() mvst_perf(s,'p2p',o),'mvst:perf:jumpInput');
        end
    end
end

function requireSolver(tc)
    tc.assumeTrue(exist('sossolve','file')==2 && exist('sedumi','file')>0, ...
        'Run mvst_setup to load SOSTOOLS and SeDuMi.');
end

function installSolverStub(tc)
    % Keep the test double inside the project and restore the search path
    % before removing it. The scalar programs declare the objective first.
    folder = tempname(fileparts(mfilename('fullpath')));
    [ok,msg] = mkdir(folder);
    tc.assertTrue(ok && isempty(msg));
    tc.addTeardown(@rmdir,folder);
    file = fullfile(folder,'mvst_sossolve.m');
    fid = fopen(file,'wt');
    tc.assertGreaterThan(fid,0);
    tc.addTeardown(@delete,file);
    closeFile = onCleanup(@() fclose(fid));
    fprintf(fid,'%s\n', ...
        'function [p,info] = mvst_sossolve(p,o)', ...
        'info = struct(''pinf'',0,''dinf'',0,''numerr'',o.nosdp.numerr);', ...
        'p.solinfo.RRx = zeros(numel(p.decvartable),1);', ...
        'p.solinfo.RRx(1:2) = [1/2; o.nosdp.value];', ...
        'end');
    clear closeFile
    tc.applyFixture(matlab.unittest.fixtures.PathFixture(folder));
    tc.assertEqual(which('mvst_sossolve'),file);
end
