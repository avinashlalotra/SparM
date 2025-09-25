clc;clear all;close all;

disp("Input Matrix A ");
A = [10  20  0  0  0  0;
    0  30  0  4  0  0;
    0   0 50 60 70  0;
    0   0  0  0  0 80]

disp("CSR Representation Of A: ");
csr_obj = CSR(A)

disp("CSC Representation Of A: ");
csc_obj = CSC(A)


disp("Reconstruction of CSR representation of A");
csr_reconstructed = csr_obj.reconstruct()

disp("Reconstruction of CSC representation of A");
csr_reconstructed = csc_obj.reconstruct()