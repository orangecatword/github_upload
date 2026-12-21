% 每个时间段断开一条线路 1 2 3 4
% f 0.1567 r_load 0.9752 Rps 0.9700 num = 200
% f 0.1580 r_load 0.9754 Rps 0.9704 num = 500
% f 0.1588 r_load 0.9742 Rps 0.9689 num = 1000

% 每个时间段断开两条线路 2 4 6 8
% f 0.2402 r_load 0.9464 Rps 0.9373 num = 200
% f 0.2392 r_load 0.9485 Rps 0.9198 num = 500
% f 0.2388 r_load 0.9491 Rps 0.9385 num = 1000

es_nodes = [13,25,47,50,54,63,65,73];
Ees_max = [2.4647,2.9757,3.5047,2.1170,2.2135,2.0152,2.4864,2.2362];
H2_nodes = [3,78,89,108];
H2_max = [4.4342,4.0968,4.1260,4.1441];

n = 1000;   % 实验次数
f      = zeros(n,1); 
r_load = zeros(n,1); 
R_load = zeros(123,n);
V_bias = zeros(123,n);
Rps    = zeros(n,1);

for i=1:n
    [f(i),r_load(i),V_bias(:,i),R_load(:,i),Rps(i)] = fault_with_time(es_nodes,Ees_max,H2_nodes,H2_max);
end

f      = sum(f)/n;
r_load = sum(r_load)/n;
R_load = sum(R_load,2)/n;
V_bias = sum(V_bias,2)/n;
Rps    = sum(Rps)/n;