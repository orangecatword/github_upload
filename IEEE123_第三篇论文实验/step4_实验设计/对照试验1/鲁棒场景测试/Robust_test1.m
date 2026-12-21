function[objective] = Robust_test1(~)

%% 随机生成断路情况
n = 1000;               % 分为3种情况,蒙特卡罗生成的场景数量分别为:200 500 1000
Zij = zeros(n,122); % 断路情况
for i = 1:n
    for j = 1:122
        if rand<0.1   % 分为三种情况,断路概率分别为:0.02 0.05 0.1
            Zij(i,j)=1;
        end
    end
end

f = zeros(n,1);
r_load = zeros(n,1);
V_bias = zeros(n,123);
R_load = zeros(n,123);
Rps    = zeros(n,1);
for i = 1:n
    [f(i),r_load(i),V_bias(i,:),R_load(i,:),Rps(i)] = optimized_model1(Zij(i,:));
end

objective = sum(f)/n;
r_load = sum(r_load)/n;
Rps = sum(Rps)/n;
r_load 