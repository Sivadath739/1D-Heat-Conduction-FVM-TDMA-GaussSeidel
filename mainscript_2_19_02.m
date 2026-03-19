clc;
clear;
%======
L = 0.1;                 
A = 0.0001;               
k = 20;                   
q = 1e6;                
To = 100;                

ICTV = 10;               
dx = L/ICTV;              
N = ICTV;                 
%=====
aW = zeros(ICTV,1);
aE = zeros(ICTV,1);
aP = zeros(ICTV,1);
b  = zeros(ICTV,1);

D = k / dx;  % 

b_source = q * dx;  

for i = 1:ICTV
    if i == 1          
        aW(i) = 0;
        aE(i) = D;
        aP(i) = aE(i) + 2*D;
        b(i)  = b_source + 2*D*To;
    elseif i == ICTV  
        aW(i) = D;
        aE(i) = 0;
        aP(i) = aW(i);
        b(i)  = b_source;
    else               
        aW(i) = D;
        aE(i) = D;
        aP(i) = aW(i) + aE(i);
        b(i)  = b_source;
    end
end

%% ====================-
alpha_list = 1.00:0.05:1.20;      
iterations_alpha = zeros(length(alpha_list),1);
residual_history_all = cell(length(alpha_list),1);

tol = 1e-5;
maxIter = 10000;

for m = 1:length(alpha_list)
    alpha = alpha_list(m);
    T = zeros(ICTV,1);          
    residual_history = [];
    
    for iter = 1:maxIter
        T_old = T;
        
        for i = 1:ICTV
            if i == 1
                TW = To;           
                TE = T(i+1);
            elseif i == ICTV
                TW = T(i-1);
                TE = T(i);         
            else
                TW = T(i-1);
                TE = T(i+1);
            end
            
            T_GS = (aW(i)*TW + aE(i)*TE + b(i))/aP(i);
            T(i) = (1-alpha)*T_old(i) + alpha*T_GS;
        end
        
        %============= Residual 
        R = 0;
        for i = 1:ICTV
            if i == 1
                TW = To;
                TE = T(i+1);
            elseif i == ICTV
                TW = T(i-1);
                TE = T(i);
            else
                TW = T(i-1);
                TE = T(i+1);
            end
            R = R + abs(aP(i)*T(i) - aW(i)*TW - aE(i)*TE - b(i));
        end
        
        residual_history = [residual_history; R];
        
        if R < tol
            break;
        end
    end
    
    iterations_alpha(m) = iter;
    residual_history_all{m} = residual_history;
end

%%================
[~, idx] = min(iterations_alpha);
alpha_opt = alpha_list(idx);
fprintf('Optimum alpha = %.2f\n', alpha_opt);

%%=========================
alpha = alpha_opt;
T = zeros(ICTV,1);

for iter = 1:maxIter
    T_old = T;
    for i = 1:ICTV
        if i == 1
            TW = To;
            TE = T(i+1);
        elseif i == ICTV
            TW = T(i-1);
            TE = T(i);
        else
            TW = T(i-1);
            TE = T(i+1);
        end
        T_GS = (aW(i)*TW + aE(i)*TE + b(i))/aP(i);
        T(i) = (1-alpha)*T_old(i) + alpha*T_GS;
    end
end

disp('Temperature Distribution (C):')
disp(T)

%% -------------------- PLOTS --------------------
% Iterations vs alpha
figure;
plot(alpha_list, iterations_alpha,'-o');
xlabel('\alpha'); ylabel('Iterations');
title('Iterations vs Relaxation Factor');

% Residual history
figure; hold on;
for m = 1:length(alpha_list)
    semilogy(residual_history_all{m});
end
xlabel('Iteration'); ylabel('Residual');
title('Residual vs Iteration');
legend(string(alpha_list)); hold off;

% Temperature profile
x = linspace(dx/2, L-dx/2, ICTV);
figure;
plot(x, T,'-o');
xlabel('Length (m)'); ylabel('Temperature (C)');
title('Temperature Distribution');

%% Print results in matrix form for optimum alpha
%% Add boundary nodes for printing and plotting
x_new = [0; linspace(dx/2, L-dx/2, ICTV)'; L];  % Include start and end points
T_new = [To; T; T(end)];                        % Include fixed left BC and insulated end

%% Print results in matrix form
fprintf('\nTemperature Distribution including boundaries:\n');
fprintf('-------------------------------------------\n');
fprintf('| Node | Position (m) | Temperature (°C) |\n');
fprintf('-------------------------------------------\n');
for i = 1:length(x_new)
    fprintf('| %3d  |    %6.4f    |      %8.2f    |\n', i, x_new(i), T_new(i));
end
fprintf('-------------------------------------------\n');

%% Plot
figure;
plot(x_new, T_new,'-o','LineWidth',1.5)
xlabel('Position along rod (m)')
ylabel('Temperature (°C)')
title('Steady-State Temperature Distribution')
grid on