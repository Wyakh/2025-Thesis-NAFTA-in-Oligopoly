% This function calculates de Omega matrix in Caliendo - Parro (2009)
% Inputs are A = alphas, B = bethas, G = I-O matrix, Dinp = trade shares,
% tarifap = tarifs, Fp = trade weighted tariffs

function [PQ] = expenditure(alphas,T,B,G,Dinp,taup,Fp,VAn,wf0,Sn,J,N)%%ADD T

% [J N] = size(A);
IA  = zeros(J*N,J*N);
I_F = 1 - Fp;
for n = 1:1:N
    IA(1 + (n-1)*J : n*J, 1 + (n-1)*J : n*J) = kron(alphas(:,n),I_F(:,n)');
end

% THIS SECTION is INTERESTED
Pit = Dinp./(taup);
Bt  = 1-B;
BP  = zeros(size(Pit));
for j = 1:1:J
    BP(1 + (j-1)*N:j*N, :) = kron(ones(N,1),Bt(j,:)).*Pit(1 + (j-1)*N:j*N, :);
end

NBP = zeros(size(BP'));

for j = 1:1:N
    for n = 1:1:N
        NBP(j , 1 + (n-1)*J : n*J) = BP([n:N:J*N], j);
    end
end

NNBP = kron(NBP,ones(J,1));
GG   = kron(ones(1,N),G);
GP = GG.*NNBP;

%%% BUILD ON GP
%%%%%%%%%FIRST LIST 1240 x 1.
% Preallocate the output
new_column = zeros(1240,1);
% Loop over the 31 blocks (countries)
for n = 1:31
    % Rows corresponding to country n:
    block_rows = (n-1)*40 + 1 : n*40;  % e.g. 1:40, then 41:80, etc.

    % Extract the 40×40 block from G
    G_block = G(block_rows, :);  % 40×40

    % Sum each column => 1×40 row vector
    col_sums = sum(G_block, 1);

    % Transpose to make it 40×1, then place into new_column
    new_column(block_rows) = col_sums.';
end

%%%%%%%First Matrix of GAMMA
diagonal_matrix_gamma = diag(1 ./ (1 - new_column));

%%%%%%%Second Matrix of SUM
bloc_matrix_of_sum = kron(eye(31), ones(40,40));

%%%%%%%Third Matrix of THETA
T_repetition = kron(ones(31,1), T);
diagonal_matrix_oneoverTheta = diag(T_repetition);

%%%%%%%Forth Matrix of ALPHA
alphaVec = reshape(alphas, [J*N, 1]); 
diagonal_matrix_alpha = spdiags(alphaVec, 0, J*N, J*N);

%%%%%%%NEW MATRIX
new_term_of_expenditure = diagonal_matrix_alpha * diagonal_matrix_oneoverTheta * bloc_matrix_of_sum * GP;





%FINAL CALCULATION
OM = eye(J*N,J*N) - (GP + IA + new_term_of_expenditure); %%%% ADD NEW TERM!!!
Vb =    alphas.*kron(ones(J,1),(wf0.*VAn)'); %WAGE INCOME ---RHS
Vb = reshape(Vb,J*N,1); %WAGE INCOME -- RHS
Bb =  -alphas.*((Sn)*ones(1,J))'; %DEFICIT --- RHS
Bb = reshape(Bb,J*N,1); %DEFICIT --- RHS

DD1 = (OM^-1)*Vb; %SOLVING
DD2 = (OM^-1)*Bb; %SOLVING
PQ =  DD1 + DD2; %SOLVING
PQ = reshape(PQ,J,N); %SOLVING

