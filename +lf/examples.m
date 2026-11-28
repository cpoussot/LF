function [G,S,nu,ny,ph] = examples(CAS)

ph = [];
switch CAS
    case 'siso_vsimple' % Very simple
        ny  = 1;
        nu  = 1;
        S   = ss(tf([1 1],[1 5]));
        S.E = eye(length(S.A));
        %
        ph.dx   = @(t,x,u) S.A*x + S.B*u;
        ph.y    = @(x,u)   S.C*x + S.D*u;
    case 'siso_simple' % simple
        ny  = 1;
        nu  = 1;
        S   = ss(tf(1,[1 0.01 1]));
        S.E = eye(length(S.A));
        %
        ph.dx   = @(t,x,u) S.A*x + S.B*u;
        ph.y    = @(x,u)   S.C*x + S.D*u;
    case 'siso_rand'
        rng(1234)
        ny  = 1;
        nu  = 1;
        S   = stabsep(rss(100,ny,nu),'Offset',1e-2);
        S.E = eye(length(S.A));
        S.D = zeros(ny,nu);
        %
        ph.dx   = @(t,x,u) S.A*x + S.B*u;
        ph.y    = @(x,u)   S.C*x + S.D*u;
    case 'mimo_rand'
        ny  = 4;
        nu  = 3;
        S   = stabsep(rss(100,ny,nu),1e-2);
        S.E = eye(length(S.A));
        S.D = 2*ones(ny,nu);
        %
        ph.dx   = @(t,x,u) S.A*x + S.B*u;
        ph.y    = @(x,u)   S.C*x + S.D*u;
    case 'mimo_large' % Full I/O 
        ni  = 7;
        nu  = ni;
        ny  = ni+2;
        S   = stabsep(rss(5*ni,ny,nu),1e-2);
        n   = length(S.A);
        S.E = eye(n);
        %S.B = rand(ni,nu);
        %S.C = rand(ny,ni);
        S.D = 0*ones(ny,nu);
        %
        ph.dx   = @(t,x,u) S.A*x + S.B*u;
        ph.y    = @(x,u)   S.C*x + S.D*u;
    %%% PASSIVE
    case 'siso_passive_simple' % Very simple
        ny  = 1;
        nu  = 1;
        S   = ss(tf([2 4],[1 1]));
        S.E = eye(length(S.A));
        %
        [~,ph]  = lf.passive2ph(S);
        In      = eye(length(S.a));
        ph.h    = @(s) ((ph.G+ph.P).'*ph.Q)*((s*In-(ph.J-ph.R)*ph.Q)\(ph.G-ph.P))+(ph.N+ph.S);
        ph.dx   = @(t,x,u) ((ph.J-ph.R)*ph.Q)*x + (ph.G-ph.P)*u;
        ph.y    = @(x,u) ((ph.G+ph.P).'*ph.Q)*x + (ph.N+ph.S)*u;
        % %
        % ph.dx   = @(t,x,u) S.A*x + S.B*u;
        % ph.y    = @(x,u) S.C*x + S.D*u;
    case 'siso_passive_aca' % Passive RLC by ACA
        A   = [-20 -10 0 0 0; 10 0 -10 0 0; 0 10 0 -10 0; 0 0 10 0 -10; 0 0 0 10 -2];
        B   = [20 0 0 0 0]';
        nu  = size(B,2);
        ny  = nu;
        C   = B';
        D   = 2*eye(nu);
        E   = eye(size(A));
        S   = dss(A,B,C,D,E);
        %
        [~,ph]  = lf.passive2ph(S);
        In      = eye(length(S.a));
        ph.h    = @(s) ((ph.G+ph.P).'*ph.Q)*((s*In-(ph.J-ph.R)*ph.Q)\(ph.G-ph.P))+(ph.N+ph.S);
        ph.dx   = @(t,x,u) ((ph.J-ph.R)*ph.Q)*x + (ph.G-ph.P)*u;
        ph.y    = @(x,u) ((ph.G+ph.P).'*ph.Q)*x + (ph.N+ph.S)*u;
        % %
        % ph.dx   = @(t,x,u) A*x + B*u;
        % ph.y    = @(x,u) C*x + D*u;
    case 'mimo_passive_aca' % Passive RLC by ACA
        A   = [-20 -10 0 0 0; 10 0 -10 0 0; 0 10 0 -10 0; 0 0 10 0 -10; 0 0 0 10 -2];
        B   = [20 0 0 0 0; 0 0 20 0 0; 0 0 0 0 1]';
        nu  = size(B,2);
        ny  = nu;
        C   = B';
        D   = 2*eye(nu);
        E   = eye(size(A));
        S   = dss(A,B,C,D,E);
        %
        [~,ph]  = lf.passive2ph(S);
        In      = eye(length(S.a));
        ph.h    = @(s) ((ph.G+ph.P).'*ph.Q)*((s*In-(ph.J-ph.R)*ph.Q)\(ph.G-ph.P))+(ph.N+ph.S);
        ph.dx   = @(t,x,u) ((ph.J-ph.R)*ph.Q)*x + (ph.G-ph.P)*u;
        ph.y    = @(x,u) ((ph.G+ph.P).'*ph.Q)*x + (ph.N+ph.S)*u;
        % %
        % ph.dx   = @(t,x,u) A*x + B*u;
        % ph.y    = @(x,u) C*x + D*u;
    case 'siso_passive_gugercin' % Passive RLC by Serkan
        [A,B,C,D]   = lf.circuit_sparse(300, .1, 1, .1, .1);
        %[A,B,C,D]   = lf.circuit_sparse(20, .1, 1, .1, .1);
        nu          = size(B,2);
        ny          = nu;
        S           = ss(A,B,C,D);
        %
        [~,ph]  = lf.passive2ph(S);
        In      = eye(length(S.a));
        ph.h    = @(s) ((ph.G+ph.P).'*ph.Q)*((s*In-(ph.J-ph.R)*ph.Q)\(ph.G-ph.P))+(ph.N+ph.S);
        ph.dx   = @(t,x,u) ((ph.J-ph.R)*ph.Q)*x + (ph.G-ph.P)*u;
        ph.y    = @(x,u) ((ph.G+ph.P).'*ph.Q)*x + (ph.N+ph.S)*u;
        % %
        % ph.dx   = @(t,x,u) A*x + B*u;
        % ph.y    = @(x,u) C*x + D*u;
    case 'msd'
        %m = 10; b = 3; k = 1;
        m = 1; b = 1; k = 1;
        %
        n   = 2;
        ny  = 1;
        nu  = ny;
        % SS X=[x dx]
        E   = eye(n);
        A   = [0 1; -k/m -b/m];
        B   = [0; 1/m];
        C   = [0 1];
        D   = 0*10;
        S   = dss(A,B,C,D,E);
        % 
        In      = eye(n);
        ph.J    = [0 1; -1 0]/m;
        ph.R    = [0 0; 0 b]/m^2;
        ph.Q    = [k 0; 0 m];
        ph.G    = [0; 1/m];
        ph.P    = [0; 0];
        ph.N    = 0;
        ph.S    = D;
        ph.Wcal = [ ph.R  ph.P; ph.P' ph.S];
        ph.Vcal = [-ph.J -ph.G; ph.G' ph.N];
        ph.h    = @(s) ((ph.G+ph.P).'*ph.Q)*((s*In-(ph.J-ph.R)*ph.Q)\(ph.G-ph.P))+(ph.N+ph.S);
        ph.dx   = @(t,x,u) ((ph.J-ph.R)*ph.Q)*x + (ph.G-ph.P)*u;
        ph.y    = @(x,u) ((ph.G+ph.P).'*ph.Q)*x + (ph.N+ph.S)*u;
    case 'heat'
        A       = load('+lf/heatA.mat'); A = A.A;
        A       = A-1e-3*eye(length(A));
        E       = load('+lf/heatE.mat'); E = E.E;
        B       = load('+lf/heatB.mat'); B = B.B;
        S       = dss(A,B,B',0,E);
        nu      = size(B,2);
        ny      = nu;
        %
        [~,ph]  = lf.passive2ph(S);
        In      = eye(length(S.a));
        ph.h    = @(s) ((ph.G+ph.P).'*ph.Q)*((s*In-(ph.J-ph.R)*ph.Q)\(ph.G-ph.P))+(ph.N+ph.S);
        ph.dx   = @(t,x,u) ((ph.J-ph.R)*ph.Q)*x + (ph.G-ph.P)*u;
        ph.y    = @(x,u) ((ph.G+ph.P).'*ph.Q)*x + (ph.N+ph.S)*u;
end
%
[A,B,C,D,E] = dssdata(S);
G           = @(s) C*((s*E-A)\B)+D;