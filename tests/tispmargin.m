classdef tispmargin < matlab.unittest.TestCase
%TISPMARGIN  Check the index and the signed storage in the original LMI.
    methods (TestClassSetup)
        function paths(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            if exist(fullfile(root,'mvst_setup.m'),'file')
                addpath(root); mvst_setup('quiet',true);
            end
            tc.assumeTrue(exist('sosprogram','file')==2 && exist('sedumi','file')~=0, ...
                          'SOSTOOLS and SeDuMi required.');
        end
    end
    methods (Test)
        function oscillators(tc)
            % S=diag(1,1/k) gives 0.99. A stationary second moment
            % of unit input power bounds every feasible index from above.
            B=[1;0]; C=B'; D=.5; L=B/10;
            for data=[1 2 1;1 1 2]
                k=data(1); b=data(2); A=[0 1;-k -b];
                [nu,P]=mvst_isp_margin_ct(A,B,C,D,{}, {L});
                tc.check(A,B,C,D,{zeros(2)},{L},nu,P);
                x=1e-4; y=1e-6; r=-b*y/k; c=-r-.005; h=k*x+b*r-y;
                X=[x r c;r y h;c h 1];
                tc.assertGreaterThan(min(eig(X)),0);
                F=[A B]*X(:,1:2);
                tc.assertEqual(F+F'+L*L',zeros(2),'AbsTol',1e-17);
                tc.verifyLessThanOrEqual(nu,1+2*c);
                tc.verifyGreaterThan(nu,.99-1e-6);
            end
        end
        function sharedNoise(tc)
            % For scalar A=-1, B=C=1, G=H=1 the fixed-S bound is
            % 1-S-(1-2*S)^2/S. Its maximum is 5-2*sqrt(5).
            [nu,P]=mvst_isp_margin_ct(-1,1,1,.5,{1},{1});
            tc.check(-1,1,1,.5,{1},{1},nu,P);
            tc.verifyEqual(nu,5-2*sqrt(5),'AbsTol',1e-6);
            % A second, independent input channel changes the penalty.
            [nu,P]=mvst_isp_margin_ct(-1,1,1,.5,{1},{1,1});
            tc.check(-1,1,1,.5,{1,0},{1,1},nu,P);
            tc.verifyEqual(nu,5-2*sqrt(6),'AbsTol',1e-6);
        end
        function modeTwo(tc)
            A=-3*eye(2); B=[1;0]; C=[.5 1]; D=.5;
            G={.2*eye(2)}; H={.1*B};
            [nu,P]=mvst_isp_margin_ct(A,B,C,D,G,H);
            tc.check(A,B,C,D,G,H,nu,P);
            tc.verifyGreaterThanOrEqual(nu,.9951);
            tc.verifyLessThanOrEqual(nu,.99517);
        end
        function rescaling(tc)
            % Changing state and time units preserves the index.
            for f=[1e-8 1e8;1e-6 1e6]
                a=f(1); b=f(2); A=a*[0 1;-1 -1];
                B=a*b*[1;0]; C=[1,0]/b; D=.5; L=.1*sqrt(a)*b*[1;0];
                [nu,P]=mvst_isp_margin_ct(A,B,C,D,{}, {L});
                tc.verifyEqual(nu,.99,'AbsTol',1e-6);
                tc.check(A/a,B/(a*b),C*b,D,{zeros(2)},{L/(b*sqrt(a))},nu,P*(a*b^2));
            end
        end
        function singularCases(tc)
            [nu,P]=mvst_isp_margin_ct(0,1,1,0);
            tc.verifyEqual([nu,P],[0,-1]);
            % 2*A+G^2=0 forces (B+G*H)*S=C.
            [nu,P]=mvst_isp_margin_ct(-.5,1,1,0,{1},{1});
            tc.verifyEqual([nu,P],[-.5,-.5]);
            [nu,P]=mvst_isp_margin_ct(1,0,0,0);
            tc.verifyEqual([nu,P],[0,0]);
            [nu,P]=mvst_isp_margin_ct(-1,1,1e6,0);
            tc.verifyEqual([nu,P],[0,-1e6]);
        end
        function losslessOscillator(tc)
            % The storage derivative equals 2*w*x1. No positive
            % input index is possible with zero feedthrough.
            A=[0 1;-2 0]; B=[1;0]; C=B'; S=diag([1 .5]);
            [nu,P]=mvst_isp_margin_ct(A,B,C,0);
            tc.verifyEqual(nu,0);
            tc.verifyEqual(P,-S);
            tc.check(A,B,C,0,{},{},nu,P);
            % A change of coordinates gives a nondiagonal storage.
            T=[1 -1;0 1]; D=-.25;
            [nu,P]=mvst_isp_margin_ct(T*A/T,T*B,C/T,D,{zeros(2)},{zeros(2,1)});
            tc.verifyEqual(nu,2*D);
            tc.verifyEqual(P,-(T.'\S)/T);
            tc.check(T*A/T,T*B,C/T,D,{},{},nu,P);
        end
        function oscillatorWithDisturbanceDiffusion(tc)
            A=[0 1;-2 0]; B=[1;0]; C=B'; S=diag([1 .5]);
            [nu,P]=mvst_isp_margin_ct(A,B,C,0,{}, {B});
            tc.verifyEqual(nu,-1);
            tc.verifyEqual(P,-S);
            tc.check(A,B,C,0,{zeros(2)},{B},nu,P);
            % A stationary second moment rules out any larger index.
            X=diag([1 2]); K=-2*C; F=A+B*K; G=B*K;
            tc.verifyEqual(F*X+X*F'+G*X*G',zeros(2));
            tc.verifyEqual(2*C*X*K'/(K*X*K'),nu);
            for h=[1-2^-10,1,1+2^-10]
                [nu,P]=mvst_isp_margin_ct(A,B,C,.5,{}, {h*B});
                tc.verifyEqual(nu,1-h^2);
                tc.check(A,B,C,.5,{zeros(2)},{h*B},nu,P);
            end
        end
        function losslessNoiseChannels(tc)
            % Two independent disturbance diffusions, in changed coordinates.
            T=[1 -1;0 1]; A=T*[0 1;-2 0]/T; B=T(:,1); C=[1 0]/T;
            H={T(:,1),T(:,2)};
            [nu,P]=mvst_isp_margin_ct(A,B,C,.5,{zeros(2)},H);
            tc.verifyEqual(nu,-.5);
            tc.check(A,B,C,.5,{zeros(2),zeros(2)},H,nu,P);
            % The input penalty has a nonzero off-diagonal entry.
            A=blkdiag([0 1;-2 0],[0 1;-4 0]);
            B=[1 0;0 0;0 1;0 0]; C=B'; D=zeros(2);
            H={[1 1;0 1;0 0;0 0]};
            [nu,P]=mvst_isp_margin_ct(A,B,C,D,{},H);
            tc.verifyEqual(nu,-(5+sqrt(17))/4,'AbsTol',1e-12);
            tc.check(A,B,C,D,{zeros(4)},H,nu,P);
        end
        function losslessNoiseChecks(tc)
            A=[0 1;-2 0]; B=[1;0]; C=B';
            tc.verifyError(@() mvst_isp_margin_ct(A,B,C,0,{}, {B'}), ...
                           'mvst:isp_margin_ct:data');
            tc.verifyError(@() mvst_isp_margin_ct(A,B,C+[0 1e-5],0,{}, {B}), ...
                           'mvst:isp_margin_ct:unverified');
            tc.verifyError(@() mvst_isp_margin_ct(A,B,C,0,{.1*eye(2)}, {B}), ...
                           'mvst:isp_margin_ct:unverified');
        end
        function losslessSeveralPorts(tc)
            A=blkdiag([0 1;-2 0],[0 1;-4 0]);
            B=[1 0;0 0;0 1;0 0]; C=B'; D=[.25 .125;-.125 .25];
            [nu,P]=mvst_isp_margin_ct(A,B,C,D);
            tc.verifyEqual(nu,.5);
            tc.verifyEqual(P,-diag([1 .5 1 .25]));
            tc.check(A,B,C,D,{},{},nu,P);
        end
        function losslessWithUnreachableState(tc)
            A=blkdiag([0 1;-2 0],-1); B=[1;0;0]; C=B';
            [nu,P]=mvst_isp_margin_ct(A,B,C,0);
            tc.verifyEqual(nu,0);
            tc.check(A,B,C,0,{},{},nu,P);
        end
        function losslessReversedOutput(tc)
            % Equality would require a negative storage along B.
            A=[0 1;-2 0]; B=[1;0];
            tc.verifyError(@() mvst_isp_margin_ct(A,B,-B',0), ...
                           'mvst:isp_margin_ct:unverified');
        end
        function multiplePorts(tc)
            A=-eye(2); B=eye(2); C=diag([1,-1]); D=[1 .2;-.2 .5];
            [nu,P]=mvst_isp_margin_ct(A,B,C,D);
            tc.check(A,B,C,D,{},{},nu,P);
            tc.verifyEqual(nu,-1,'AbsTol',1e-6);
        end
        function invalidCertificates(tc)
            % A positive drift forces S=0. The cross block then cannot vanish.
            tc.verifyError(@() mvst_isp_margin_ct(1,1,1,1),'mvst:isp_margin_ct:unverified');
            tc.verifyError(@() mvst_isp_margin_ct(0,1,-1,0),'mvst:isp_margin_ct:unverified');
            tc.verifyError(@() mvst_isp_margin_ct(-1,1,1,1,{NaN},{}),'mvst:isp_margin_ct:data');
            tc.verifyError(@() mvst_isp_margin_ct(-1,1,1,1,{},{[1 1]}),'mvst:isp_margin_ct:data');
        end
    end
    methods (Access=private)
        function check(tc,A,B,C,D,G,H,nu,P)
            S=-P;
            tc.verifyEqual(S,S');
            tc.verifyGreaterThanOrEqual(min(eig(S)),-1e-12);
            M=[A'*S+S*A,S*B-C';B'*S-C,nu*eye(size(D))-D-D'];
            for j=1:numel(G)
                V=[G{j},H{j}]; M=M+V'*S*V;
            end
            tc.verifyLessThanOrEqual(max(eig((M+M')/2)),1e-12);
        end
    end
end
