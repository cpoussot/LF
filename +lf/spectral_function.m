function [phi,info] = spectral_function(H)

A   = H.A;
B   = H.B;
C   = H.C;
D   = H.D;
E   = H.E;
n   = length(A);
m   = size(B,2);
if isempty(E)
    E = eye(n);
end
Z   = zeros(n,n);
Ee  = blkdiag(E,E');
Ae  = [A Z; Z -A'];
Be  = [B; C'];
Ce  = [C -B'];
De  = D+D';
% SZ
AA          = [Ae Be; Ce De];
EE          = [E Z zeros(n,m); Z E' zeros(n,m); zeros(m,2*n+m)];
[SZv,SZ]    = eig(AA,EE);
SZ          = diag(SZ);
% phi
phi         = @(s) Ce*((s*Ee-Ae)\Be)+De;
% info
info.S      = dss(Ae,Be,Ce,De,Ee);
info.sz     = SZ;
info.sz_ev  = SZv;


