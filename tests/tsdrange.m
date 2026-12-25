classdef tsdrange < matlab.unittest.TestCase
%TSDRANGE  Regression checks for periodic and aperiodic held-input designs.
% The example plant has an unstable drift and actuated diffusion.
% The 25-period tests below are numerical comparisons for periodic
% sampling. EX_STABZ_SDRANGE also checks the common quadratic form
% for arbitrary periods in [0.01,0.49].
    properties (Constant)
        A  = [0 1; 2 0.1];
        B  = [0; 1];
        Ac = 0.2*eye(2);
        B1 = 0.1*[0; 1];
        Tc = 0.25;
        deg = 4;
        tol = 1e-7;
    end

    methods (TestClassSetup)
        function addPaths(tc)
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);                 % matlab/
            addpath(root); addpath(fullfile(root, 'lib'));
            tc.assumeTrue(exist('sossolve','file')==2, 'SOSTOOLS (sossolve) not on the path: run mvst_setup');
            tc.assumeTrue(exist('sedumi','file')>0, 'SeDuMi not on the path: run mvst_setup');
        end
    end

    methods
        function r = solve(tc, h, mode)
            plant = struct('A',tc.A,'Bu',tc.B,'Ac',tc.Ac,'Bc',tc.B1);
            r = mvst_stabz_sd_range(plant, struct('Tmin',tc.Tc-h,'Tmax',tc.Tc+h, ...
                                                  'mode',mode,'deg',tc.deg));
        end
    end

    methods (Test)
        % (1) at h=0 scheduled and constant coincide and are both feasible.
        function periodicCoincide(tc)
            rs = tc.solve(0,'scheduled');
            rc = tc.solve(0,'constant');
            tc.verifyGreaterThan(rs.slack, tc.tol, 'scheduled must be feasible at h=0.');
            tc.verifyGreaterThan(rc.slack, tc.tol, 'constant must be feasible at h=0.');
            tc.verifyEqual(rs.slack, rc.slack, 'AbsTol', 1e-4, ...
                'at h=0 the two programs are the same LMI, so their slacks coincide.');
        end

        % (2) scheduled tolerates a wider window than constant.
        function scheduledWiderThanConstant(tc)
            hrep = 0.2*tc.Tc;                       % representative nonzero window
            rs = tc.solve(hrep,'scheduled');
            rc = tc.solve(hrep,'constant');
            tc.verifyGreaterThan(rs.slack, tc.tol, ...
                'scheduled must stay feasible at the representative window.');
            tc.verifyFalse(rc.feas);
            tc.verifyEmpty(rc.KJ);
            tc.verifyEmpty(rc.KJfun);
            tc.verifyTrue(isfield(rc.solverInfo,'numerr'));
        end

        % (3) periodic checks for the scheduled gain.
        function scheduledCertifiesMonodromy(tc)
            hrep = 0.2*tc.Tc; Tmin = tc.Tc-hrep; Tmax = tc.Tc+hrep;
            rs = tc.solve(hrep,'scheduled');
            tc.assertTrue(rs.feas);
            tc.verifyEmpty(rs.KJ);
            rad = tsdrange.windowRadius(tc.A,tc.B,tc.Ac,tc.B1, rs.KJfun, Tmin, Tmax, false);
            tc.verifyLessThan(rad, 1, ...
                'recovered scheduled gain must drive the monodromy radius below 1.');
        end

        % (4) golden compare of the representative scheduled gain K_J(Tc).
        function goldenGain(tc)
            here = fileparts(mfilename('fullpath'));
            gold = fullfile(here,'golden','data','ex_stabz_sdrange.tex');
            tc.assumeTrue(isfile(gold), 'golden file present');
            KsTc_gold = tsdrange.readMacroRow(gold, 'StabzSdrKsTc');
            rs = tc.solve(0.2*tc.Tc,'scheduled');
            KsTc = rs.KJfun(tc.Tc);
            tc.verifyEqual(KsTc(:).', KsTc_gold(:).', 'AbsTol', 5e-3, ...
                'recovered scheduled K_J(Tc) must reproduce the golden value.');
        end

        % (5) SLACK at h=0: feasible and at least as good as constant (Finsler
        %     dilation is lossless at a single period, so it cannot be worse).
        function slackAtLeastAsGoodAtZero(tc)
            rx = tc.solve(0,'slack');
            rc = tc.solve(0,'constant');
            tc.verifyGreaterThan(rx.slack, tc.tol, 'slack must be feasible at h=0.');
            tc.verifyGreaterThanOrEqual(rx.slack, rc.slack - 1e-6, ...
                'slack (dilated) must be at least as good as constant at h=0.');
        end

        % (6) SLACK tolerates a wider window than constant: feasible at a
        %     representative nonzero window where the constant program is not.
        function slackWiderThanConstant(tc)
            hrep = 0.2*tc.Tc;
            rx = tc.solve(hrep,'slack');
            rc = tc.solve(hrep,'constant');
            tc.verifyGreaterThan(rx.slack, tc.tol, ...
                'slack must stay feasible at the representative window.');
            tc.verifyFalse(rc.feas);
            tc.verifyEmpty(rc.KJ);
            tc.verifyEmpty(rc.KJfun);
            tc.verifyTrue(isfield(rc.solverInfo,'numerr'));
        end

        % (7) periodic checks for the gain from the dilated LMI
        %     across the representative window (independent lifted-space check).
        function slackCertifiesMonodromy(tc)
            hrep = 0.2*tc.Tc; Tmin = tc.Tc-hrep; Tmax = tc.Tc+hrep;
            rx = tc.solve(hrep,'slack');
            rad = tsdrange.windowRadius(tc.A,tc.B,tc.Ac,tc.B1, rx.KJfun, Tmin, Tmax, true);
            tc.verifyLessThan(rad, 1, ...
                'recovered slack constant gain must drive the monodromy radius below 1.');
        end

        % (8) golden compare of the representative slack constant gain K_J.
        function slackGoldenGain(tc)
            here = fileparts(mfilename('fullpath'));
            gold = fullfile(here,'golden','data','ex_stabz_sdrange.tex');
            tc.assumeTrue(isfile(gold), 'golden file present');
            K_gold = tsdrange.readMacroRow(gold, 'StabzSdrKslack');
            rx = tc.solve(0.2*tc.Tc,'slack');
            K = rx.KJfun(tc.Tc);
            tc.verifyEqual(K(:).', K_gold(:).', 'AbsTol', 5e-3, ...
                'recovered slack K_J must reproduce the golden value.');
        end
        function widerWindow(tc)
            rs = tc.solve(.225,'scheduled');
            rx = tc.solve(.225,'slack');
            tc.assertTrue(rs.feas && rx.feas);
            tc.verifyEqual(rx.KJfun(rx.Tmin),rx.KJfun(rx.Tmax));
            tc.verifyGreaterThan(norm(rs.KJfun(rs.Tmin)-rs.KJfun(rs.Tmax)),1e-3);
        end

        function missingDiffusionMatrix(tc)
            o = struct('Tmin',.2,'Tmax',.3);
            for p = {struct('A',1,'Bu',1,'Bc',1), ...
                     struct('A',1,'Bu',1,'Ac',1), ...
                     struct('A',1,'Bu',1,'Ac',[],'Bc',1), ...
                     struct('A',1,'Bu',1,'Ac',1,'Bc',[])}
                tc.verifyError(@()mvst_stabz_sd_range(p{1},o),'mvst:sdrange:diffusionPair');
            end
        end

        function incompatibleDiffusionMatrices(tc)
            o = struct('Tmin',.2,'Tmax',.3);
            for pair = {{tc.Ac,cat(3,tc.B1,tc.B1)}, {cat(3,tc.Ac,tc.Ac),tc.B1}, ...
                        {tc.Ac,tc.B1.'}, {tc.Ac,tc.Ac}, {tc.B1,tc.B1}, ...
                        {tc.Ac,zeros(2,1,1,2)}, {zeros(2,2,1,2),tc.B1}}
                p = struct('A',tc.A,'Bu',tc.B,'Ac',pair{1}{1},'Bc',pair{1}{2});
                tc.verifyError(@()mvst_stabz_sd_range(p,o),'mvst:sdrange:diffusionSize');
            end
        end

        function uncontrollableLongIntervals(tc)
            for T = [1e9 1e10]
                p = struct('A',1/T,'Bu',0);
                for mode = {'scheduled','slack','constant'}
                    o = struct('Tmin',.8*T,'Tmax',T,'deg',1,'mode',mode{1});
                    r = mvst_stabz_sd_range(p,o);
                    tc.verifyFalse(r.feas);
                    tc.verifyEmpty(r.KJ);
                    tc.verifyEmpty(r.KJfun);
                end
            end
        end

        function rateAndConstantGain(tc)
            p = struct('A',-1,'Bu',1);
            o = struct('Tmin',.2,'Tmax',.3,'rho',5);
            tc.verifyError(@() mvst_stabz_sd_range(p,o),'mvst:stabz:rate');
            o.rho = 1;
            o.Tmax = o.Tmin;
            r = mvst_stabz_sd_range(p,o);
            tc.assertTrue(r.feas);
            tc.verifyEqual(r.KJ,r.KJfun(.2),'AbsTol',1e-10);
        end

        function inputDiffusionPreventsStabilization(tc)
            % dx = (x+u) dt + u dW gives dE[x^2]/dt = E[x^2]+E[(x+u)^2].
            o = struct('Tmin',.2,'Tmax',.3);
            p = struct('A',1,'Bu',1);
            r = mvst_stabz_sd_range(p,o);
            tc.assertTrue(r.feas);
            p.Ac = 0; p.Bc = 1;
            r = mvst_stabz_sd_range(p,o);
            tc.verifyFalse(r.feas);
            tc.verifyEmpty(r.KJ);
            tc.verifyEmpty(r.KJfun);
        end

        function explicitZeroDiffusionTerms(tc)
            o = struct('Tmin',.2,'Tmax',.3);
            for pair = {{0,.1}, {.1,0}, {cat(3,.1,0),cat(3,0,.1)}}
                p = struct('A',1,'Bu',1,'Ac',pair{1}{1},'Bc',pair{1}{2});
                r = mvst_stabz_sd_range(p,o);
                tc.verifyTrue(r.feas);
            end
        end

        function invalidInterval(tc)
            p = struct('A',tc.A,'Bu',tc.B,'Ac',tc.Ac,'Bc',tc.B1);
            tc.verifyError(@()mvst_stabz_sd_range(p,struct('Tmin',.2,'Tmax',Inf)), ...
                'mvst:sdrange:Trange');
        end

        function requestedMargin(tc)
            p = struct('A',tc.A,'Bu',tc.B,'Ac',tc.Ac,'Bc',tc.B1);
            for kind = {'scheduled','slack','constant'}
                o = struct('Tmin',.25,'Tmax',.25,'mode',kind{1},'slack',1e-4);
                r = mvst_stabz_sd_range(p,o);
                tc.assertTrue(r.feas);
                tc.verifyEqual(r.status,'verified');
                tc.verifyEqual(r.KJfun(.25),r.KJ,'AbsTol',1e-10);
            end
        end

        function noGainForUnmetMargin(tc)
            p = struct('A',tc.A,'Bu',tc.B,'Ac',tc.Ac,'Bc',tc.B1);
            r = mvst_stabz_sd_range(p,struct('Tmin',.25,'Tmax',.25,'slack',2));
            tc.verifyFalse(r.feas);
            tc.verifyEmpty(r.KJ);
            tc.verifyEmpty(r.KJfun);
        end
    end

    methods (Static)
        function rad = windowRadius(A,B,Ac,B1, KJfun, Tmin, Tmax, isConst)
            n = size(A,1); m = size(B,2); N = n+m;
            Atil  = [A B; zeros(m,N)];  Actil = [Ac B1; zeros(m,N)];
            J0 = [eye(n) zeros(n,m); zeros(m,N)];  BJ = [zeros(n,m); eye(m)];
            Mf = mvst_liftsym(Atil, {Actil});  Ud = mvst_svecbasis(N);
            Ts = linspace(Tmin, Tmax, 25); rad = 0;
            for T = Ts
                if isConst; K = KJfun(Tmin); else; K = KJfun(T); end
                G = J0 + BJ*K;  MJ = Ud' * kron(G,G) * Ud;
                rad = max(rad, max(abs(eig(MJ*expm(T*Mf)))));
            end
        end

        function v = readMacroRow(file, name)
            % Parse "\def\NAME{\begin{bmatrix} a & b & c \end{bmatrix}}" or a
            % scalar "\def\NAME{x}" into a numeric row vector.
            txt = fileread(file);
            % NOTE: MATLAB regexp '.' matches newlines, so restrict the capture
            % to a single line with [^\r\n] to avoid spanning adjacent macros.
            tok = regexp(txt, ['\\def\\' name '\{([^\r\n]*)\}'], 'tokens', 'once');
            assert(~isempty(tok), 'macro %s not found in %s', name, file);
            body = tok{1};
            body = regexprep(body, '\\begin\{bmatrix\}|\\end\{bmatrix\}', '');
            parts = regexp(body, '&', 'split');
            v = cellfun(@(s) str2double(strtrim(s)), parts);
        end
    end
end
