// =====================================================================
// TP 03 - Differences finies - MN2 - 2iE
// Q1 a Q4 : Poisson 1D  -u'' = f sur [0,1], u(0)=alpha, u(1)=beta
// Convention : N intervalles, h=1/N, x_i=i*h, N-1 inconnues interieures
// Execution : exec("TP03_Q1_Q9_corrige.sce",-1)
// =====================================================================
clear; clc; clf();

// Dossier de sortie : evite les erreurs d'enregistrement dans le dossier temporaire
// utilise parfois par WhatsApp ou par le navigateur.
userhome = getenv("USERPROFILE", "");      // valeur par defaut : evite l'erreur si variable absente
if userhome == "" then
    outdir = pwd() + "/TP03_resultats";
else
    outdir = userhome + "/Documents/TP03_resultats";
end
if ~isdir(outdir) then
    mkdir(outdir);
end
if ~isdir(outdir) then                     // repli si la creation a echoue
    outdir = TMPDIR;
end
mprintf("Les resultats seront enregistres dans : %s\n", outdir);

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
csvWrite(T, outdir + "/convergence_poisson.csv");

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
xs2png(1, outdir + "/fig1_convergence_poisson.png");

// Pente moyenne par regression lineaire sur log-log
c = [log(h) ones(3,1)] \ log(Ei);
mprintf("\nPente (regression log-log) = %.4f (attendu 2)\n", c(1));

// Prevision theorique avant mesure :
// E_inf ~ pi^2 h^2/12 * sin(pi/2)  (x=0.5 est un noeud pour N pair)
Eprev = %pi^2*h.^2/12;
mprintf("Prevision pi^2 h^2/12 : %.4e  %.4e  %.4e\n", Eprev(1), Eprev(2), Eprev(3));


// =====================================================================
// Q5 a Q9 : diffusion FTCS, stabilite et convergence
// =====================================================================

// ---------------------------------------------------------------------
// Fonction chaleurFTCS : schema explicite FTCS pour u_t = u_xx
// N intervalles, bords nuls, temps final exactement egal a T.
// W contient les profils a tous les instants (une colonne par temps).
// ---------------------------------------------------------------------
function [x,U,r,H,dt,W]=chaleurFTCS(N,T,rcible,epsilon)
    h = 1/N;
    x = (0:N)'*h;

    m = ceil(T/(rcible*h^2) - 1e-9);      // tolerance : evite 100.00000000000001 -> 101
    dt = T/m;
    r = dt/h^2;

    U = sin(%pi*x) + epsilon*sin(19*%pi*x);
    U(1) = 0;
    U(N+1) = 0;

    H = zeros(m+1,2);                     // colonne 1 : temps
    H(1,:) = [0, max(abs(U))];            // colonne 2 : norme maximale

    W = zeros(N+1,m+1);
    W(:,1) = U;

    for n = 1:m
        Unouveau = zeros(N+1,1);          // nouveau tableau distinct
        Unouveau(1) = 0;
        Unouveau(N+1) = 0;

        for i = 2:N
            Unouveau(i) = U(i) + r*(U(i-1)-2*U(i)+U(i+1));
        end

        U = Unouveau;
        W(:,n+1) = U;
        H(n+1,:) = [n*dt, max(abs(U))];
    end
endfunction

// =====================================================================
// Q5 : Pour N=4 et r=0.4, calculer a la main la valeur au noeud
// central apres un pas. La valeur attendue est 0.7656854249...
// =====================================================================
mprintf("\n=== Q5 : calcul manuel dun pas FTCS ===\n");
N5 = 4;
h5 = 1/N5;
r5 = 0.4;
x5 = (0:N5)'*h5;
U5 = sin(%pi*x5);

// Le noeud central x=0.5 correspond a U5(3).
Ucentre0 = U5(3);
Ucentre1 = U5(3) + r5*(U5(2)-2*U5(3)+U5(4));

mprintf("U(0.5,0) = %.10f\n", Ucentre0);
mprintf("U(0.5, apres un pas) = %.10f\n", Ucentre1);
mprintf("Valeur attendue : 0.7656854249\n");

// =====================================================================
// Q6 : Programmer chaleurFTCS. Utiliser un tableau Unouveau distinct ;
// une mise a jour en place reutiliserait des voisins deja modifies et
// changerait le schema. Pour atteindre exactement T, calculer
// m=ceil(T/(r_cible*h^2)), dt=T/m et r=dt/h^2. A chaque pas,
// imposer les bords a zero. Verifier la valeur 0.36 au centre au
// deuxieme pas pour la donnee (0,0,1,0,0) et r=0.4. Comparer a une
// mise a jour en place volontairement erronee.
// =====================================================================
mprintf("\n=== Q6 : test independant de chaleurFTCS ===\n");

// Donnee initiale (0,0,1,0,0), r=0.4.
// La mise a jour doit etre simultanee : Unouveau est distinct de U.
Utest = [0;0;1;0;0];
rtest = 0.4;

for n = 1:2
    Unouveau = zeros(5,1);
    for i = 2:4
        Unouveau(i) = Utest(i) + rtest*(Utest(i-1)-2*Utest(i)+Utest(i+1));
    end
    Utest = Unouveau;
end

mprintf("Solution apres deux pas : %s\n", strcat(string(Utest')," "));
mprintf("Valeur centrale attendue au deuxieme pas : 0.36\n");

// Comparaison avec une mise a jour en place volontairement erronee.
Uplace = [0;0;1;0;0];
for n = 1:2
    for i = 2:4
        Uplace(i) = Uplace(i) + rtest*(Uplace(i-1)-2*Uplace(i)+Uplace(i+1));
    end
end
mprintf("Valeur centrale avec mise a jour en place : %.10f\n", Uplace(3));
mprintf("Cette valeur differe car des voisins deja modifies sont reutilises.\n");

// =====================================================================
// Q7 : Avec N=20, T=0.1 et r_cible=0.4, comparer la solution a la
// reference exacte u(x,t)=exp(-pi^2*t)*sin(pi*x). Tracer les profils
// aux temps 0, 0.025, 0.05 et 0.1 ; superposer la reference exacte au
// dernier temps et verifier 0 <= U_i^n <= 1 (a l'arrondi pres).
// =====================================================================
mprintf("\n=== Q7 : comparaison avec la solution exacte ===\n");
N7 = 20;
T7 = 0.1;
[x7,U7,r7,H7,dt7,W7] = chaleurFTCS(N7,T7,0.4,0);

uExact7 = exp(-%pi^2*T7)*sin(%pi*x7);
E7 = max(abs(U7-uExact7));

mprintf("N=%d | T=%.3f | m=%d | dt=%.6e | r reel=%.6f\n", ..
        N7,T7,size(H7,1)-1,dt7,r7);
mprintf("Erreur maximale a T : %.6e\n", E7);
mprintf("Minimum de U : %.6e | Maximum de U : %.6e\n", min(U7),max(U7));
mprintf("Temps final dans H : %.10f\n", H7($,1));

// Profils aux temps 0, 0.025, 0.05 et 0.1.
temps7 = [0;0.025;0.05;0.1];
indices7 = round(temps7/dt7)+1;

scf(2); clf();
plot2d(x7,W7(:,indices7),style=[1 2 3 4]);
plot2d(x7,uExact7,style=5);
legend(["t=0";"t=0.025";"t=0.05";"t=0.1";"reference exacte a T"],2);
xlabel("x"); ylabel("u(x,t)");
title("Q7 - Profils de diffusion FTCS et reference exacte");
xgrid();
xs2png(2, outdir + "/fig2_profils_diffusion.png");

// =====================================================================
// Q8 : Ajouter la perturbation Ui^0=sin(pi*x_i)+10^-6*sin(19*pi*x_i),
// avec N=20. Comparer r_cible=0.4 et 0.6 jusqu'a T=0.1. Calculer m
// et le vrai r dans chaque cas. Pour le mode k, utiliser
// G_k=1-4*r*sin^2(k*pi/(2*N)). Interpreter |G_19| avant la simulation,
// puis tracer la norme maximale en fonction du temps.
// =====================================================================
mprintf("\n=== Q8 : comparaison des rapports cibles 0.4 et 0.6 ===\n");
N8 = 20;
T8 = 0.1;
epsilon8 = 1e-6;

[x8a,U8a,r8a,H8a,dt8a,W8a] = chaleurFTCS(N8,T8,0.4,epsilon8);
[x8b,U8b,r8b,H8b,dt8b,W8b] = chaleurFTCS(N8,T8,0.6,epsilon8);

m8a = size(H8a,1)-1;
m8b = size(H8b,1)-1;

// Facteur d'amplification du mode k=19.
G19a = 1-4*r8a*sin(19*%pi/(2*N8))^2;
G19b = 1-4*r8b*sin(19*%pi/(2*N8))^2;

mprintf("r cible=0.4 : m=%d | dt=%.6e | r reel=%.8f | G19=%.8f | |G19|=%.8f\n", ..
        m8a,dt8a,r8a,G19a,abs(G19a));
mprintf("r cible=0.6 : m=%d | dt=%.6e | r reel=%.8f | G19=%.8f | |G19|=%.8f\n", ..
        m8b,dt8b,r8b,G19b,abs(G19b));
mprintf("Si |G19| est superieur a 1, le mode est amplifie : le schema est instable.\n");

scf(3); clf();
plot2d(H8a(:,1),H8a(:,2),style=2,logflag="nl");
plot2d(H8b(:,1),H8b(:,2),style=5,logflag="nl");
legend(["r cible=0.4";"r cible=0.6"],2);
xlabel("temps"); ylabel("norme maximale");
title("Q8 - Norme maximale : cas stable et cas instable");
xgrid();
xs2png(3, outdir + "/fig3_stabilite_FTCS.png");

// =====================================================================
// Q9 : Conserver le calcul avec r>1/2 comme contre-exemple et
// l'identifier comme instable : il ne represente pas un resultat
// physique. Pour la convergence stable, reprendre la donnee lisse
// u(x,0)=sin(pi*x), donc epsilon=0, et raffiner avec N=20,40,80
// et r_cible=0.4. Verifier l'ordre de l'erreur a T=0.1.
// =====================================================================
mprintf("\n=== Q9 : convergence stable pour epsilon=0 ===\n");

// Le calcul avec r cible=0.6 est conserve comme contre-exemple.
// Il ne doit pas etre interprete comme un resultat physique.
// Pour la convergence, on reprend u(x,0)=sin(pi*x), epsilon=0.
Ns9 = [20 40 80];
Tab9 = zeros(3,6);                       // N, h, m, dt, r reel, E_inf

for k = 1:3
    N9 = Ns9(k);
    [x9,U9,r9,H9,dt9,W9] = chaleurFTCS(N9,0.1,0.4,0);

    uExact9 = exp(-%pi^2*0.1)*sin(%pi*x9);
    E9 = max(abs(U9-uExact9));

    Tab9(k,:) = [N9,1/N9,size(H9,1)-1,dt9,r9,E9];
end

p20 = log(Tab9(1,6)/Tab9(2,6))/log(2);
p40 = log(Tab9(2,6)/Tab9(3,6))/log(2);

mprintf("   N       h          m          dt          r reel       E_inf       p_N\n");
for k = 1:3
    if k == 1 then
        p = p20;
    elseif k == 2 then
        p = p40;
    else
        p = %nan;
    end
    mprintf("%4d  %.5f  %6d  %.4e  %.6f  %.4e  %.4f\n", ..
            Tab9(k,1),Tab9(k,2),Tab9(k,3),Tab9(k,4),Tab9(k,5),Tab9(k,6),p);
end

mprintf("Ordre observe entre N=20 et 40 : %.4f\n",p20);
mprintf("Ordre observe entre N=40 et 80 : %.4f\n",p40);
csvWrite(Tab9, outdir + "/convergence_FTCS_Q9.csv");

// Graphe logarithmique de l'erreur en fonction du pas.
scf(4); clf();
plot2d(Tab9(:,2),Tab9(:,6),style=2,logflag="ll");
xlabel("h"); ylabel("E_inf");
title("Q9 - Convergence de FTCS a T=0.1 (echelles log-log)");
xgrid();
xs2png(4, outdir + "/fig4_convergence_FTCS.png");

// Export des historiques des deux calculs de stabilite.
csvWrite(H8a, outdir + "/historique_FTCS_stable_Q8.csv");
csvWrite(H8b, outdir + "/historique_FTCS_instable_Q8.csv");

mprintf("\nFin des questions Q1 a Q9.\n");
winopen(pwd())
