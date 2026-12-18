// =====================================================================
// TP 03 - Differences finies - MN2 - 2iE
// FICHIER GLOBAL : Q1 a Q4 (Poisson 1D), Q5 a Q9 (diffusion FTCS),
//                  Q11 a Q14 (ondes). Q10 = conclusion redigee a part.
// Convention : N intervalles, h=1/N, x_i=i*h
// Execution : exec("TP03_Q1_Q14_global.sce",-1)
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


// =====================================================================
// =====================================================================
//  MODULE ONDES : Q11 a Q14
//  Equation : u_tt = c^2 u_xx, c = 1, x dans [0,1], bords fixes, vitesse initiale nulle
//  Schema saute-mouton :
//    U^{n+1}_i = 2U^n_i - U^{n-1}_i + nu^2 (U^n_{i-1} - 2U^n_i + U^n_{i+1}),  nu = dt/h
//  Premier pas (vitesse nulle) :
//    U^1_i = U^0_i + (1/2) nu^2 (U^0_{i-1} - 2U^0_i + U^0_{i+1})
//  NB : verifier que cela correspond bien au schema de l exercice 7 du TD3.
// =====================================================================
// =====================================================================

// ---------------------------------------------------------------------
// Fonction ondes1d : a coller dans TP_03_Differences_finies_depart.sce
// a la place du bloc TODO. Renvoie [x,U,nu,H,dt,W]
//   H : (m+1)x2 = [temps, norme max] ; W : (N+1)x(m+1), tous les profils
// ---------------------------------------------------------------------
function [x,U,nu,H,dt,W]=ondes1d(N,T,nucible,g)
    h = 1/N;
    x = (0:N)'*h;
    m = ceil(T/(nucible*h) - 1e-12);       // garde-fou : evite ceil(1.0000000000000002)=2
    dt = T/m;
    nu = dt/h;                              // vrai nombre de Courant

    U0 = g(x);
    if abs(U0(1))>1e-12 | abs(U0(N+1))>1e-12 then
        error("Donnee initiale incompatible avec les bords nuls");
    end

    W = zeros(N+1, m+1);
    H = zeros(m+1, 2);

    Uold = U0;                              // niveau n-1
    W(:,1) = Uold;  H(1,:) = [0, max(abs(Uold))];

    Ucur = zeros(N+1,1);                    // niveau n (premier pas avec facteur 1/2)
    Ucur(2:N) = Uold(2:N) + 0.5*nu^2*(Uold(1:N-1) - 2*Uold(2:N) + Uold(3:N+1));
    W(:,2) = Ucur;  H(2,:) = [dt, max(abs(Ucur))];

    for n = 2:m
        Unew = zeros(N+1,1);                // niveau n+1 (bords restent nuls)
        Unew(2:N) = 2*Ucur(2:N) - Uold(2:N) + nu^2*(Ucur(1:N-1) - 2*Ucur(2:N) + Ucur(3:N+1));
        Uold = Ucur;  Ucur = Unew;
        W(:,n+1) = Ucur;  H(n+1,:) = [n*dt, max(abs(Ucur))];
    end
    U = Ucur;
endfunction

// =====================================================================
// Q11 : test independant, N=4, T=0.2, nucible=0.8, g=sin(pi x)
// m = ceil(0.2/(0.8*0.25)) = 1  ->  centre = 1 + 0.32*(sqrt(2)-2) = 0.81254834...
// =====================================================================
mprintf("\n=== Q11 ===\n");
deff("y=gsin(x)","y=sin(%pi*x)");
deff("y=gzero(x)","y=0*x");

[x,U,nu,H,dt,W] = ondes1d(4, 0.2, 0.8, gsin);
mprintf("nu=%g | dt=%g | centre=%.8f (attendu 0.81254834)\n", nu, dt, U(3));
mprintf("taille W = %d x %d (attendu %d x %d)\n", size(W,1), size(W,2), 5, size(H,1));
mprintf("bords nuls a tous les temps : %d\n", bool2s(max(abs(W(1,:)))==0 & max(abs(W($,:)))==0));
mprintf("temps final (derniere ligne de H) = %.12f (T=0.2)\n", H($,1));

[x,U0,nu0,H0,dt0,W0] = ondes1d(4, 0.2, 0.8, gzero);
mprintf("g=0 : norme max de la solution = %g (attendu 0)\n", max(abs(W0)));

// Donnee incompatible : doit lever une erreur
deff("y=gbad(x)","y=1+0*x");
ierr = execstr("ondes1d(4,0.2,0.8,gbad)","errcatch");
mprintf("donnee incompatible refusee : %d (attendu 1)\n", bool2s(ierr<>0));
lasterror();

// =====================================================================
// Q12 : convergence, N=20,40,80, T=0.4, nucible=0.8
// reference exacte : u(x,T) = cos(pi T) sin(pi x). Ordre attendu : ~2
// =====================================================================
mprintf("\n=== Q12 : convergence ===\n");
T12 = 0.4;
Ns12 = [20 40 80];
T12tab = zeros(3,6);                        // N, h, dt, nu, Einf, p_N
for k = 1:3
    N = Ns12(k);
    [x,U,nu,H,dt,W] = ondes1d(N, T12, 0.8, gsin);
    E = max(abs(U - cos(%pi*T12)*sin(%pi*x)));
    T12tab(k,:) = [N, 1/N, dt, nu, E, %nan];
end
T12tab(1,6) = log(T12tab(1,5)/T12tab(2,5))/log(2);
T12tab(2,6) = log(T12tab(2,5)/T12tab(3,5))/log(2);   // p_80 non defini
mprintf("   N      h          dt         nu        Einf        p_N\n");
for k = 1:3
    mprintf("%4d  %.5f  %.6f  %.4f  %.4e  %8.4f\n", T12tab(k,1),T12tab(k,2),T12tab(k,3),T12tab(k,4),T12tab(k,5),T12tab(k,6));
end
csvWrite(T12tab, outdir + "/convergence_ondes.csv");

// Graphique log-log avec pente 2 de reference + profils du mode
h12 = T12tab(:,2); E12 = T12tab(:,5);
scf(11); clf();
subplot(1,2,1);
plot2d(h12, [E12 (E12(1)/h12(1)^2)*h12.^2], style=[2 1], logflag="ll");
legend(["E_inf","pente 2 (reference)"], 2);
xlabel("h"); ylabel("erreur max a T=0.4");
title("Ondes : convergence (log-log)"); xgrid();

// Profils du mode aux temps 0, 0.25, 0.5, 0.75 (temps atteints exactement, N=80)
subplot(1,2,2);
tt = [0 0.25 0.5 0.75]; coul = [1 2 3 5];
xx = (0:80)'/80;
for j = 1:4
    if tt(j)==0 then
        Uj = gsin(xx);
    else
        [xx,Uj,nuj,Hj,dtj,Wj] = ondes1d(80, tt(j), 0.8, gsin);
        mprintf("t=%.2f : temps final atteint = %.12f, nu=%.4f\n", tt(j), Hj($,1), nuj);
    end
    plot2d(xx, Uj, style=coul(j));
end
plot2d(xx, cos(%pi*0.75)*sin(%pi*xx), style=-1);   // reference exacte a t=0.75 (marqueurs)
legend(["t=0","t=0.25","t=0.5","t=0.75","exact t=0.75"], 1);
xlabel("x"); ylabel("u"); title("Mode propre a plusieurs temps"); xgrid();
xs2png(11, outdir + "/fig5_ondes_convergence_mode.png");

// Pourquoi un dephasage est possible meme si le calcul est stable ?
// Le schema est stable (nu<=1) mais dispersif : le mode k discret oscille a la pulsation w_h
// donnee par sin(w_h dt/2) = nu sin(k pi h/2), differente de w = k pi.
// L ecart de phase est en O(h^2) et croit avec le temps : stabilite (borne) != exactitude de phase.

// =====================================================================
// Q13 : deux fronts, impulsion compacte (HYPOTHESE : bosse en cos^2 de demi-largeur w)
// A ADAPTER si l impulsion du TD3 est differente (triangle, creneau, etc.) :
// il suffit de modifier la fonction bump.
// d Alembert (c=1, v0=0) : u(x,t) = 1/2 [u0(x-t) + u0(x+t)], u0 prolongee par 0
// =====================================================================
mprintf("\n=== Q13 ===\n");
function y=bump(x,x0,w)
    y = zeros(size(x,1), size(x,2));
    idx = find(abs(x-x0) < w);
    y(idx) = cos(%pi*(x(idx)-x0)/(2*w)).^2;
endfunction
function y=dalembert(x,t,x0,w)
    y = 0.5*(bump(x-t,x0,w) + bump(x+t,x0,w));
endfunction

w13 = 0.1; N13 = 200;
deff("y=g13(x)","y=bump(x,0.5,0.1)");
// Validite temporelle : la reference est valable tant que le support de u0 n a pas touche un bord,
// c.-a-d. t < min(x0, 1-x0) - w
mprintf("x0=0.5 : reference valable pour t < %.3f (donc OK jusqua 0.2)\n", min(0.5,1-0.5)-w13);

scf(12); clf();
t13 = [0 0.05 0.1 0.15 0.2];
coul13 = [1 2 3 5 6];
for j = 1:5
    if t13(j)==0 then
        xx = (0:N13)'/N13; Uj = g13(xx); nuj = %nan;
    else
        [xx,Uj,nuj,Hj,dtj,Wj] = ondes1d(N13, t13(j), 0.8, g13);
    end
    Ej = max(abs(Uj - dalembert(xx, t13(j), 0.5, w13)));
    mprintf("t=%.2f | nu=%.4f | erreur max vs dAlembert = %.3e\n", t13(j), nuj, Ej);
    plot2d(xx, Uj, style=coul13(j));
end
plot2d(xx, dalembert(xx,0.2,0.5,w13), style=-1);       // reference au dernier temps
legend(["t=0","t=0.05","t=0.1","t=0.15","t=0.2","dAlembert t=0.2"], 1);
xlabel("x"); ylabel("u"); title("Impulsion : deux fronts et reference de dAlembert"); xgrid();
xs2png(12, outdir + "/fig6_ondes_impulsion.png");

// Transfert : centre initial deplace a 0.4
x0b = 0.4;
deff("y=g13b(x)","y=bump(x,0.4,0.1)");
tL = x0b - w13;            // le front GAUCHE touche x=0 en premier
tR = (1-x0b) - w13;        // le front droit touche x=1 plus tard
mprintf("\nx0=0.4 : front gauche touche x=0 a t=%.3f ; front droit touche x=1 a t=%.3f\n", tL, tR);
mprintf("-> derniere date utilisable pour la reference simple : t < %.3f\n", tL);

tc = [0.1 0.2 0.25 0.35];     // 0.35 > tL : la reference nest plus valable (reflexion)
res13 = zeros(4,3);
for j = 1:4
    [xx,Uj,nuj,Hj,dtj,Wj] = ondes1d(N13, tc(j), 0.8, g13b);
    Ej = max(abs(Uj - dalembert(xx, tc(j), x0b, w13)));
    res13(j,:) = [tc(j), nuj, Ej];
    note = "";
    if tc(j) >= tL then note = "  <-- reference invalide (reflexion)"; end
    mprintf("t=%.2f | erreur max vs dAlembert = %.3e%s\n", tc(j), Ej, note);
end
csvWrite(res13, outdir + "/ondes_impulsion_x04.csv");
// Apres tL, il faut prolonger u0 en fonction impaire de periode 2 (reflexion avec changement de signe).

// =====================================================================
// Q14 : contre-exemple controle. N=40, T=1, g = sin(pi x) + 1e-6 sin(39 pi x)
// Amplification du mode k : lambda^2 - 2 s lambda + 1 = 0, s = 1 - 2 nu^2 sin^2(k pi/(2N))
// |s|<=1 : |lambda|=1 (stable) ; |s|>1 : une racine de module > 1 (instable)
// =====================================================================
mprintf("\n=== Q14 ===\n");
N14 = 40; T14 = 1; k14 = 39;
deff("y=g14(x)","y=sin(%pi*x)+1e-6*sin(39*%pi*x)");
scf(13); clf();
coul14 = [2 5];
cibles = [0.8 1.1];
leg = [];
for j = 1:2
    [x,U,nu,H,dt,W] = ondes1d(N14, T14, cibles(j), g14);
    m = size(H,1)-1;
    s = 1 - 2*nu^2*sin(k14*%pi/(2*N14))^2;
    lam = s + [1 -1]*sqrt(s^2 - 1 + 0*%i);          // racines (complexes si |s|<1)
    rho = max(abs(lam));
    mprintf("nucible=%.1f | m=%d | nu reel=%.4f | s=%.4f | |lambda|max=%.4f | amplification predite 1e-6*rho^m = %.3e | norme max finale = %.3e\n", ..
            cibles(j), m, nu, s, rho, 1e-6*rho^m, H($,2));
    plot2d(H(:,1), H(:,2), style=coul14(j), logflag="nl");
    leg = [leg, "nu cible " + string(cibles(j)) + " (nu reel " + string(round(nu*1e4)/1e4) + ")"];
    csvWrite(H, outdir + "/normes_ondes_nu" + string(cibles(j)) + ".csv");
    if j==2 then xinst = x; end
end
// Reference continue bornee : max_x |cos(pi t) sin(pi x) + 1e-6 cos(39 pi t) sin(39 pi x)| <= 1 + 1e-6
tr = linspace(0, T14, 400)';
Href = zeros(400,1);
for n = 1:400
    Href(n) = max(abs(cos(%pi*tr(n))*sin(%pi*xinst) + 1e-6*cos(k14*%pi*tr(n))*sin(k14*%pi*xinst)));
end
plot2d(tr, Href, style=1, logflag="nl");
leg = [leg, "reference continue (bornee)"];
legend(leg, 2);
xlabel("t"); ylabel("norme max (echelle log)");
title("Ondes : calcul stable vs instable (nu>1 = contre-exemple a conserver)");
xgrid();
xs2png(13, outdir + "/fig7_ondes_normes_stable_instable.png");

// Rappel : un deplacement negatif ou une norme oscillante ne prouve pas l instabilite
// (la solution exacte oscille). L instabilite se lit dans la croissance exponentielle
// de la norme au-dessus de la borne continue 1+1e-6, conforme a rho^m predit.

mprintf("\nFin des questions Q1 a Q14. Resultats dans : %s\n", outdir);
if getos() == "Windows" then
    winopen(outdir);
end
