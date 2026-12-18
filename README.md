# TP 03 – Différences finies (MN2, 2iE, S4 2026–2027)

Poisson 1D, diffusion FTCS et propagation d'ondes en différences finies, sous Scilab.

## Membres du groupe 3

| Membre | identifant github | Contribution |
|---|---|---|
| KABORE S Alice | 20100465 | Module ondes (Q11 à Q14), assemblage du fichier global, rapport |
| NIKIEMA P A Kader | 202407779 | (Q1–Q4) |
| OUEDRAOGO Awa | 20240998 | (Q5–Q9) |

## Version de Scilab

Version scilab 2025.1.0; 2027.0.0; 2026.1.0.

## Contenu du dépôt

- `TP03_Q1_Q14_global.sce` : script complet (Poisson 1D, FTCS, ondes).
- `TP03_rapport.tex` / `TP03_rapport.pdf` : rapport avec tableaux, figures et conclusion (Q10).
- `TP03_resultats/` : résultats produits par le script.
  - Figures : `fig1_convergence_poisson.png`, `fig2_profils_diffusion.png`, `fig3_stabilite_FTCS.png`, `fig4_convergence_FTCS.png`, `fig5_ondes_convergence_mode.png`, `fig6_ondes_impulsion.png`, `fig7_ondes_normes_stable_instable.png`.
  - Tableaux CSV : `convergence_poisson.csv`, `convergence_FTCS_Q9.csv`, `historique_FTCS_stable_Q8.csv`, `historique_FTCS_instable_Q8.csv`, `convergence_ondes.csv`, `ondes_impulsion_x04.csv`, `normes_ondes_nu0.8.csv`, `normes_ondes_nu1.1.csv`.

## Commande de relance

Dans la console Scilab, depuis le dossier contenant le script :

```scilab
exec("TP03_Q1_Q14_global.sce", -1)
```

Les figures et les CSV sont écrits dans `TP03_resultats/` (dossier `Documents` de l'utilisateur sous Windows, sinon dossier courant). Le chemin exact est affiché dans la console. Pour recompiler le rapport, copier les PNG à côté de `TP03_rapport.tex` puis lancer `pdflatex TP03_rapport.tex` (deux fois).

## Fonctions principales

- `poisson1d(N,source,alpha,beta)` : Poisson 1D, bords ajoutés une seule fois au second membre, résolution par `A\b`.
- `chaleurFTCS(N,T,rcible,epsilon)` : schéma FTCS avec tableau `Unouveau` distinct, `m = ceil(T/(rcible*h^2))`, temps final exactement `T`.
- `ondes1d(N,T,nucible,g)` : schéma saute-mouton, premier pas avec facteur 1/2, trois niveaux de temps distincts, refus d'une donnée incompatible avec les bords. Renvoie `[x,U,nu,H,dt,W]`.

## Vérifications indépendantes

- Q1 : vérification à la main du système pour N = 4 ; solution (7/16, 3/4, 15/16).
- Q2 : tests affine et quadratique, erreur < 1e-10 pour N = 4, 10, 20.
- Q3–Q4 : rapport d'erreur qui tend vers 4, pente log-log proche de 2, comparaison à la prévision π²h²/12.
- Q5 : valeur centrale 0,7656854249 après un pas.
- Q6 : valeur centrale 0,36 au deuxième pas pour (0,0,1,0,0) ; comparaison à une mise à jour en place erronée.
- Q8 : facteur d'amplification G₁₉ prévu avant la simulation.
- Q11 : valeur centrale 0,81254834 pour N = 4, T = 0,2, νcible = 0,8 ; tests g = 0, bords nuls, taille de W, refus d'une donnée incompatible.
- Q12 : comparaison à cos(πT) sin(πx).
- Q13 : comparaison à la formule de d'Alembert, avec date de validité justifiée.
- Q14 : amplification du mode 39 prévue par les racines de λ² − 2sλ + 1 = 0, puis comparée à la simulation.

## Hypothèses à connaître

- Le schéma des ondes est le schéma saute-mouton classique ; à confronter à l'exercice 7 du TD3.
- L'impulsion compacte de Q13 est une bosse en cos² de demi-largeur 0,1, modifiable dans la fonction `bump`.

## Aide reçue

Une IA (Claude, Anthropic) a été utilisée pour l'assistance à l'écriture du code du module ondes, l'assemblage du fichier global, la rédaction de ce README et la mise en forme LaTeX du rapport. Les calculs, vérifications et choix restent ceux du groupe.
