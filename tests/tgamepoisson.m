classdef tgamepoisson < matlab.unittest.TestCase
    %TGAMEPOISSON  Finite-horizon Poisson game tests.
    methods (TestClassSetup)
        function paths(~)
            root = fileparts(fileparts(mfilename('fullpath')));
            addpath(root,fullfile(root,'lib'));
        end
    end
    methods (Test)
        function scaledJump(tc)
            % J=0 gives p(s)=q*(1-exp(-s)). The strict disturbance sign
            % on the whole horizon requires gamma^2>p(1).
            for q = [1 1e-8]
                exact = sqrt(q*(1-exp(-1)));
                for params = {{},{1e-6}}
                    [g,P,h] = mvst_game_gamma_ct_poisson(0,0,0,{},{0},1,q,1,1, ...
                        {0},{1},{1},params{1}{:});
                    tc.verifyTrue(h.converged);
                    tc.verifyGreaterThan(g,exact);
                    tc.verifyEqual(P,exact^2,'RelTol',1e-8);
                    tc.verifyEqual(h.thetaMin,g^2-P,'AbsTol',1e-12*q);
                    tc.verifyGreaterThan(h.thetaMin,h.threl*g^2);
                    if isempty(params{1})
                        tc.verifyLessThan(g,1.002*exact);
                    else
                        tc.verifyLessThan(g,1.000002*exact);
                    end
                end
            end
        end
        function failedUpperSearch(tc)
            % The mathematical value 2e6 exceeds the numerical cap.
            for params = {{},{1e-6}}
                tc.verifyError(@() mvst_game_gamma_ct_poisson(0,0,0,{},{1},1,2e6,1,1, ...
                    {},{},{},params{1}{:}),'mvst:game_gamma_ct_poisson:nohi');
            end
        end
        function finiteEscape(tc)
            % A state-only identity reset cancels out, p(s)=g*tan(s/g).
            [g,P,h] = mvst_game_gamma_ct_poisson(0,0,1,{},{1},1,1,1,1,[],[],[],1e-5);
            tc.verifyGreaterThan(g,2/pi);
            tc.verifyLessThan(g,(2/pi)*1.00002);
            tc.verifyTrue(h.converged);
            tc.verifyEqual(P,g*tan(1/g),'RelTol',1e-4);
        end
        function terminalScaling(tc)
            % The second terminal entry does not affect the first mode.
            % Its exact solution g*tan(s/g) escapes before s=1 for g=.63.
            args = {zeros(2),zeros(2,1),[1;0],{},{eye(2)},1,diag([1 1e-24]),1};
            term = diag([0 1]);
            tc.verifyError(@() mvst_game_dre_ct_poisson(args{:},.63,[0 1],term,1e-10), ...
                'mvst:game_dre_ct_poisson:integration');
            [~,P] = mvst_game_dre_ct_poisson(args{:},.7,[0 1],term,1e-10);
            tc.verifyEqual(P(:,:,1),diag([.7*tan(1/.7) 1]),'AbsTol',1e-8);
        end
        function rejectBadPivots(tc)
            bad = 'mvst:game_dre_ct_poisson:integration';
            tc.verifyError(@() mvst_game_dre_ct_poisson(0,0,0,{},{0},1,1,1,.5, ...
                [0 1],0,1e-9,[],{1},[]),bad);
            % A negative terminal weight makes the control pivot negative.
            tc.verifyError(@() mvst_game_dre_ct_poisson(0,0,0,{},{0},1,1,1,1, ...
                [0 1],-2,1e-9,{1},[],{1}),bad);
        end
        function shiftedHorizon(tc)
            % The zero-rate jump would have the wrong sign if active.
            [t,P,Ku,Kw] = mvst_game_dre_ct_poisson(0,0,0,{},{0,1},[1;0],1,1,1, ...
                [2 3],.3,1e-10,[],{[],3},[]);
            tc.verifyEqual(t([1 end]),[2;3]);
            tc.verifyGreaterThan(min(diff(t)),0);
            tc.verifyEqual(P(:),1-.7*exp(t-3),'AbsTol',1e-9);
            tc.verifyEqual(Ku,zeros(size(P)));
            tc.verifyEqual(Kw,zeros(size(P)));
        end
        function controlOnly(tc)
            % A constant solution with control weight 4. The reset
            % contribution at p=1 is 4/5-1, canceled by Q=1/5.
            [~,P] = mvst_game_dre_ct_poisson(0,0,0,{},{1},1,.2,1,1, ...
                [0 1],1,[],{1},[],{4});
            tc.verifyEqual(P,ones(size(P)),'AbsTol',1e-12);
        end
        function jointInputs(tc)
            % Check the reduction against a full static block solve.
            P = [1 .2;.2 2]; U = [1 .2;0 2]; W = [.1;.3];
            R = [2 .3;.3 1]; B = [U W]; J = [1 0;.3 1]; g = 2;
            M = B.'*P*B+blkdiag(R,-g^2);
            H = P-P*B*(M\(B.'*P));
            Q = .7*(P-J.'*H*J);
            [~,Y] = mvst_game_dre_ct_poisson(zeros(2),zeros(2,1),zeros(2,1), ...
                {},{J},.7,(Q+Q.')/2,1,g,[0 1],P,1e-9,{U},{W},{R});
            tc.verifyEqual(Y(:,:,1),P,'AbsTol',1e-11);
        end
        function mixedWeights(tc)
            % The second direction has the same tangent solution as in
            % finiteEscape after rescaling the disturbance level.
            for q = [1e-12 1e-24]
                [g,P,h] = mvst_game_gamma_ct_poisson(zeros(2),zeros(2,1),[0;1], ...
                    {},{eye(2)},1,diag([1 q]),1,1,[],[],[],1e-6);
                tc.verifyTrue(h.converged);
                tc.verifyGreaterThan(g,2*sqrt(q)/pi);
                tc.verifyLessThan(g,1.000002*2*sqrt(q)/pi);
                tc.verifyEqual(P(1,1),1,'AbsTol',1e-10);
            end
        end
        function rotatedCost(tc)
            A = [0 1;2 -.5]; B = [0;1]; E = [1;0]; J = {1.25*eye(2)};
            T = [1 .5;2 3]; g = 3;
            [~,P,Ku,Kw] = mvst_game_dre_ct_poisson(A,B,E,{.2*eye(2)},J,.5, ...
                eye(2),1,g,[0 2],eye(2),1e-10,{B/2},{E/2},{1});
            [~,Y,U,W] = mvst_game_dre_ct_poisson(T\(A*T),T\B,T\E,{.2*eye(2)}, ...
                J,.5,T.'*T,1,g,[0 2],T.'*T,1e-10,{T\(B/2)},{T\(E/2)},{1});
            tc.verifyEqual(Y(:,:,1),T.'*P(:,:,1)*T,'RelTol',1e-8);
            tc.verifyEqual(Y(:,:,end),T.'*T);
            tc.verifyEqual(U(:,:,1),Ku(:,:,1)*T,'RelTol',1e-8);
            tc.verifyEqual(W(:,:,1),Kw(:,:,1)*T,'RelTol',1e-8);
        end
        function noJumps(tc)
            [t,P] = mvst_game_dre_ct_poisson(-1,0,0,{}, {},[],1,1,2,[0 1]);
            tc.verifyEqual(P(:),(1-exp(2*(t-1)))/2,'AbsTol',1e-7);
        end
        function zeroCost(tc)
            [g,P,h] = mvst_game_gamma_ct_poisson(-1,0,1,{},{1},1,0,1,1);
            tc.verifyEqual(P,0);
            tc.verifyEqual(h.lo,0);
            tc.verifyFalse(h.converged);
            tc.verifyLessThan(g,1e-12);
        end
        function invalidTolerance(tc)
            f = @(tol) mvst_game_gamma_ct_poisson(-1,0,1,{},{1},1,1,1,1,[],[],[],tol);
            tc.verifyError(@() f(0),'MATLAB:notGreaterEqual');
        end
    end
end
