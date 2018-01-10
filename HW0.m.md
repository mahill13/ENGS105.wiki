% HW0
% Madison Hill
B = importdata('B.dat');

figure(1);
subplot(2,2,1);
plot(1:6, diag(B), '--k');
hold on;
plot(1:6, diag(B), 'or');
title('Diagonal of B vs. Row index');
xlabel('Row index');
ylabel('Diagonal Entry');
ylim( [0 0.02] );

subplot(2,2,2);
plot(1:6, -sqrt(diag(B)), '--k');
hold on;
plot(1:6, -sqrt(diag(B)), 'or');
title('Neg Sqrt of B Diagonal vs. Row index');
xlabel('Row index');
ylabel('Diagonal Entry');

subplot(2,2,3);
plot(1:6, B(3,:), '--k');
hold on;
plot(1:6, B(3,:), 'or');
title('Third Row of B');
xlabel('Column Index');
ylabel('Value');

% get 2nd sub diagonal
subdiag = zeros(1,4);
for i=1:4 
    subdiag(i) = B(i+2,i);
end
subplot(2,2,4);
plot(1:4, subdiag, '--k');
hold on;
plot(1:4, subdiag, 'or');
title( '2nd Subdiagonal of B');
xlabel('Column index');
ylabel('Value');

%%
C = importdata('C.dat');
[m,n] = size(C);

figure(2);
subplot(2,2,1);
plot(1:m, diag(C), '--k');
hold on;
plot(1:m, diag(C), 'or');
title('Diagonal of C vs. Row index');
xlabel('Row index');
ylabel('Diagonal Entry');
ylim( [0 .001] );

subplot(2,2,2);
plot(1:m, -sqrt(diag(C)), '--k');
hold on;
plot(1:m, -sqrt(diag(C)), 'or');
title('Neg Sqrt of C Diagonal vs. Row index');
xlabel('Row index');
ylabel('Diagonal Entry');

subplot(2,2,3);
plot(1:m, C(3,:), '--k');
hold on;
plot(1:m, C(3,:), 'or');
title('Third Row of C');
xlabel('Column Index');
ylabel('Value');

% get 2nd sub diagonal
subdiag2 = zeros(1,m-2);
for i=1:m-2 
    subdiag2(i) = C(i+2,i);
end
subplot(2,2,4);
plot(1:m-2, subdiag2, '--k');
hold on;
plot(1:m-2, subdiag2, 'or');
title( '2nd Subdiagonal of C');
xlabel('Column index');
ylabel('Value');
