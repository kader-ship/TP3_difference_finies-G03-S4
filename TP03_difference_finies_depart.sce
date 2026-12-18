// =====================================================================
// TP 03 - Differences finies - MN2 - 2iE
// Q1 a Q4 : Poisson 1D  -u'' = f sur [0,1], u(0)=alpha, u(1)=beta
// Convention : N intervalles, h=1/N, x_i=i*h, N-1 inconnues interieures
// Execution : exec("TP03_Q1_Q4_Poisson.sce",-1)
// =====================================================================
clear; clc; clf();

// ---------------------------------------------------------------------
// Fonction poisson1d (a copier dans TP_03_Differences_finies_depart.sce
// a la place du bloc TODO)
// ---------------------------------------------------------------------
function [x,U,rho]=poisson1d(N,source,alpha,beta)
    h = 1/N;
    x = (0:N)'*h;                          // N+1 noeuds (colonne)
    n = N-1;                               // inconnues interieures
    A = 2*eye(n,n) - diag(ones(n-1,1),1) - diag(ones(n-1,1),-1);
    F = h^2 * source(x(2:N));              // vectorise : une valeur par noeud
    F(1) = F(1) + alpha;                   // bords ajoutes UNE fois,
    F(n) = F(n) + beta;                    // sans second facteur h^2
    Ui  = A\F;                             // pas d'inverse explicite
    U   = [alpha; Ui; beta];
    rho = max(abs((A*Ui - F)/h^2));        // residu du systeme non redimensionne
endfunction

// =====================================================================
// Q1 : verification a la main pour N=4, f=2, alpha=0, beta=1
// =====================================================================
mprintf("\n=== Q1 ===\n");
h = 1/4;
A4 = [2 -1 0; -1 2 -1; 0 -1 2];
b4 = [h^2*2; h^2*2; h^2*2 + 1];            // 1/8, 1/8, 9/8
Ucal = A4\b4;
Ures = [7/16; 3/4; 15/16];
mprintf("Solution A\\b      : %s\n", strcat(string(Ucal'), "  "));
mprintf("(7/16,3/4,15/16)  : %s\n", strcat(string(Ures'), "  "));
mprintf("Residu |A*U-b|max : %.2e\n", max(abs(A4*Ures-b4)));
x4 = [1/4; 1/2; 3/4];
mprintf("u(x)=2x-x^2 aux noeuds : %s\n", strcat(string((2*x4-x4.^2)'), "  "));

// =====================================================================
// Q2 : tests affine et quadratique + transfert
// =====================================================================
mprintf("\n=== Q2 : tests affine / quadratique ===\n");
deff("y=f0(x)","y=0*x");                   // renvoie un vecteur de meme taille
deff("y=f2(x)","y=2+0*x");
for N = [4 10 20]
    [x,U,r1] = poisson1d(N,f0,1,3);        // solution 1+2x
    e1 = max(abs(U-(1+2*x)));
    [x,V,r2] = poisson1d(N,f2,0,1);        // solution 2x-x^2
    e2 = max(abs(V-(2*x-x.^2)));
    mprintf("N=%3d | affine=%.2e | quad=%.2e | taille=%d | bords U=(%g,%g) V=(%g,%g)\n", ..
            N, e1, e2, size(U,1), U(1), U($), V(1), V($));
    if e1>1e-10 | e2>1e-10 | size(U,1)<>N+1 then
        error("Test echoue : verifier signe du stencil, bords, second membre");
    end
end

// Transfert : u*(x)=1+2x+sin(2*pi*x) -> f=4*pi^2*sin(2*pi*x), alpha=1, beta=3
mprintf("\n=== Q2 : transfert u*=1+2x+sin(2 pi x) ===\n");
deff("y=ftrans(x)","y=4*%pi^2*sin(2*%pi*x)");
for N = [20 40 80]
    [x,U,r] = poisson1d(N,ftrans,1,3);
    E = max(abs(U-(1+2*x+sin(2*%pi*x))));
    mprintf("N=%3d | Einf=%.3e | prevu ~ pi^2 h^2/3 = %.3e\n", N, E, %pi^2*(1/N)^2/3);
end

// =====================================================================
// Q3 : etude de convergence, f=pi^2 sin(pi x), u=sin(pi x)
// =====================================================================
mprintf("\n=== Q3 : tableau de convergence ===\n");
deff("y=src(x)","y=%pi^2*sin(%pi*x)");
Ns = [20 40 80];
T  = zeros(3,6);                           // N, h, Einf, E2h, p_N, rho
for k = 1:3
    N = Ns(k); h = 1/N;
    [x,U,rho] = poisson1d(N,src,0,0);
    e    = U - sin(%pi*x);
    Einf = max(abs(e));                    // i=0..N
    E2h  = sqrt(h*sum(e(2:N).^2));         // i=1..N-1
    T(k,:) = [N, h, Einf, E2h, %nan, rho];
end
T(1,5) = log(T(1,3)/T(2,3))/log(2);        // p_20
T(2,5) = log(T(2,3)/T(3,3))/log(2);        // p_40 ; p_80 non defini

mprintf("   N      h        Einf        E2h         p_N       rho_inf\n");
for k = 1:3
    mprintf("%4d  %.4f  %.4e  %.4e  %8.4f  %.3e\n", T(k,1),T(k,2),T(k,3),T(k,4),T(k,5),T(k,6));
end
mprintf("Rapports Einf : %.3f (attendu -> 4)  %.3f\n", T(1,3)/T(2,3), T(2,3)/T(3,3));
csvWrite(T,"convergence_poisson.csv");

// =====================================================================
// Q4 : erreur en fonction de h, echelles log-log, pente 2 de reference
// =====================================================================
h  = T(:,2);  Ei = T(:,3);  E2 = T(:,4);
Cref = Ei(1)/h(1)^2;                       // droite de pente 2 passant par le 1er point
scf(1); clf();
plot2d(h, [Ei E2 Cref*h.^2], style=[2 5 1], logflag="ll");
xs = gce(); 
legend(["E_inf","E_2,h","pente 2 (reference)"], 2);
xlabel("h"); ylabel("erreur");
title("Poisson 1D : erreur en fonction de h (echelles log-log)");
xgrid();
xs2png(1, "fig1_convergence_poisson.png");

// Pente moyenne par regression lineaire sur log-log
c = [log(h) ones(3,1)] \ log(Ei);
mprintf("\nPente (regression log-log) = %.4f (attendu 2)\n", c(1));

// Prevision theorique avant mesure :
// E_inf ~ pi^2 h^2/12 * sin(pi/2)  (x=0.5 est un noeud pour N pair)
mprintf("Prevision pi^2 h^2/12 : %.4e  %.4e  %.4e\n", %pi^2*h.^2/12);
