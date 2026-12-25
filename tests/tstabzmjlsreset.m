classdef tstabzmjlsreset < matlab.unittest.TestCase
    methods (Test)
        function commonReset(tc)
            % At switch rate one the second moment exponent is J^2-3.
            md = mvst_mode(-1,0,1,1);
            for J = {[],1,2}
                s = mvst_system({md,md},'Pi',[-1 1;1 -1],'J',J{1});
                for data = {s,mvst.System.fromstruct(s)}
                    for opts = {struct(),struct('class','mjls')}
                        solve = @() mvst_stabilize(data{1},opts{1});
                        if isequal(J{1},2)
                            tc.verifyError(solve,'mvst:stabilize:mjlsReset');
                        else
                            r = solve();
                            tc.verifyTrue(r.check.stable);
                        end
                    end
                end
            end
        end
        function modeReset(tc)
            md = mvst_mode(-1,0,1,1);
            second = md;
            second.J = 2;
            s = mvst_system({md,second},'Pi',[-1 1;1 -1]);
            tc.verifyError(@() mvst_stabilize(s),'mvst:stabilize:mjlsReset');
        end
    end
end
