function D = ex_steer_data()
%EX_STEER_DATA  Use the Chapter 6 coefficients without additive forcing.
%   The matrices W in EX_DATA specify the average-cost problems. The
%   covariance steering examples retain only the multiplicative noise.
D = ex_data();
D.sd.W(:) = 0;
for name = {'ct','mjls','sw'}
    for j = 1:numel(D.(name{1}).modes)
        D.(name{1}).modes{j}.W(:) = 0;
    end
end
end
