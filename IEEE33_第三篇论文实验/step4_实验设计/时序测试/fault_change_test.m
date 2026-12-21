% 每个时间段断开一条线路 1 2 3 4
% f 0.2766 r_load 0.9610 Rps 0.9841 num = 200
% f 0.2652 r_load 0.9654 Rps 0.9866 num = 500
% f 0.2767 r_load 0.9604 Rps 0.9838 num = 1000

% 每个时间段断开两条线路 2 4 6 8
% f 0.5711 r_load 0.8404 Rps 0.9216 num = 200
% f 0.5372 r_load 0.8522 Rps 0.9198 num = 500
% f 0.5319 r_load 0.8545 Rps 0.9203 num = 1000

es_nodes = [9 32] ;
Ees_max = [0.2363 0.3316];
H2_nodes = [7];
H2_max = [0.8911];
n = 1000;   % 实验次数
f      = zeros(n,1); 
r_load = zeros(n,1); 
R_load = zeros(33,n);
V_bias = zeros(33,n);
Rps    = zeros(n,1);

for i=1:n
    [f(i),r_load(i),V_bias(:,i),R_load(:,i),Rps(i)] = fault_with_time(es_nodes,Ees_max,H2_nodes,H2_max);
end

f      = sum(f)/n;
r_load = sum(r_load)/n;
R_load = sum(R_load,2)/n;
V_bias = sum(V_bias,2)/n;
Rps    = sum(Rps)/n;
Rps