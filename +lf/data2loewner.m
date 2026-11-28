function [la,mu,W,V,R,L] = data2loewner(puls,G0)

id1         = 2:2:length(puls);
id2         = 1:2:length(puls);
[ny,nu,nw]  = size(G0);
%
la_     = 1i*puls(id1);
mu_     = 1i*puls(id2);
Gla_    = G0(:,:,id1);
Gmu_    = G0(:,:,id2);
%
kk = 1;
la = []; W = zeros(ny,nu,length(id1));
for ii = 1:length(la_)
    la          = [la la_(ii)  conj(la_(ii))];
    W(:,:,kk)   =      Gla_(:,:,ii); kk = kk + 1;
    W(:,:,kk)   = conj(Gla_(:,:,ii)); kk = kk + 1;
end
kk = 1;
mu = []; V = zeros(ny,nu,length(id2));
for ii = 1:length(mu_)
    mu          = [mu mu_(ii)  conj(mu_(ii))];
    V(:,:,kk)   =      Gmu_(:,:,ii); kk = kk + 1;
    V(:,:,kk)   = conj(Gmu_(:,:,ii)); kk = kk + 1;
    %V  = [V  Gmu_(ii) conj(Gmu_(ii))];
end
%WW(1,1,:) = W; W = WW;
%VV(1,1,:) = V; V = VV;
%
k   = length(la);
q   = length(mu);
for ii = 1:2:k; R(1:nu,ii) = rand(nu,1)+1i*rand(nu,1); R(1:nu,ii+1) = conj(R(1:nu,ii)); end
for ii = 1:2:q; L(ii,1:ny) = rand(1,ny)+1i*rand(1,ny); L(ii+1,1:ny) = conj(L(ii,1:ny)); end
% R   = ones(1,k);
% L   = ones(q,1);
%