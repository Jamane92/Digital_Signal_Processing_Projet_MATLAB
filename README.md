# Digital_Signal_Processing_Projet_MATLAB

Ce projet a été réalisé individuellement pendant mon **semestre d'échange à l'Universiti Malaya** (Kuala Lumpur, Malaisie), dans le cadre du cours **KIE3007 – Digital Signal Processing** (semestre 1, 2024/2025).

**Le principe :** j'ai enregistré un court extrait de ma voix et je l'ai envoyé au professeur. Il m'a renvoyé ce même enregistrement auquel il avait ajouté un **bruit haute fréquence**, ainsi qu'une fiche de paramètres imposés. À moi de :
1. **identifier** précisément, par analyse de Fourier, la fréquence à laquelle le bruit apparaît ;
2. **concevoir à la main un filtre numérique FIR** passe-bas par la **méthode de la fenêtre de Kaiser**, sans utiliser la fonction `kaiser()` de MATLAB, interdite par le sujet ;
3. **filtrer** le signal par convolution et vérifier le résultat, à l'oreille comme sur les spectres.

| Paramètre imposé | Valeur |
| :--- | :--- |
| Fréquence de passage $f_{pass}$ | 7 780 Hz |
| Tolérance $\delta$ (ondulation / atténuation) | 0,0012 |
| Fréquence d'échantillonnage $F_s$ | 48 kHz |
| Durée du signal | ≈ 10 s |

Les fichiers audio sont dans [`data/`](data/) : l'enregistrement original ([`Son.m4a`](data/Son.m4a)), la version bruitée envoyée par le professeur ([`23102273_noisy.wav`](data/23102273_noisy.wav)) et le résultat filtré ([`23102273_filtered.wav`](data/23102273_filtered.wav)).

> ⚠️ Le fichier bruité contient un sifflement aigu : baissez le volume avant de l'écouter.

## Sommaire

- [1. Analyse des signaux](#1-analyse-des-signaux)
- [2. Identification de la fréquence du bruit](#2-identification-de-la-fréquence-du-bruit)
- [3. Conception du filtre FIR par fenêtre de Kaiser](#3-conception-du-filtre-fir-par-fenêtre-de-kaiser)
- [4. Filtrage par convolution](#4-filtrage-par-convolution)
- [5. Spectrogramme](#5-spectrogramme)
- [6. Structure du filtre](#6-structure-du-filtre)
- [Résultats et analyse critique](#résultats-et-analyse-critique)
- [Lancer le projet](#lancer-le-projet)
- [Structure du dépôt](#structure-du-dépôt)
- [Le cours KIE3007](#le-cours-kie3007)

## 1. Analyse des signaux

Première étape : tracer l'enregistrement original et la version bruitée, dans le domaine temporel et dans le domaine fréquentiel (module de la FFT, axe en Hz).

<p align="center">
<img width="900" src="media/figures/01_signaux_original_bruite.png" alt="Signaux original et bruité, temps et fréquence" />
</p>

- **Domaine temporel** : le signal bruité garde la forme de la voix, mais il est « épaissi » par une composante ajoutée sur toute la durée, y compris dans les silences.
- **Domaine fréquentiel** : l'énergie de la voix est concentrée dans les basses fréquences, sous quelques kHz. Le bruit apparaît comme un **plateau large bande** qui démarre brutalement vers 12 kHz et s'étend jusqu'à la fréquence de Nyquist (24 kHz). Le bruit représente environ **27 % de l'énergie totale** du signal bruité.

## 2. Identification de la fréquence du bruit

Le sujet demande de trouver la fréquence de démarrage du bruit avec une précision d'au moins 0,01 × 10⁴ Hz (100 Hz). C'est aussi la **fréquence d'arrêt $f_{stop}$** du filtre. En zoomant sur le spectre du signal bruité, en échelle linéaire, la montée brutale est très nette :

<p align="center">
<img width="800" src="media/figures/07_zoom_frequence_arret.png" alt="Zoom sur l'apparition du bruit" />
</p>

$$f_{stop} = 1{,}18 \times 10^4 \text{ Hz} = 11{,}8 \text{ kHz}$$

**Première approche, exploratoire.** Avant de concevoir le filtre FIR demandé, j'ai validé l'identification du bruit avec un « filtre idéal » brutal : mettre à zéro les coefficients de la FFT dans la bande du bruit, puis revenir dans le domaine temporel par FFT inverse. Ça confirmait que le bruit se trouvait bien dans cette bande. Mais cette méthode n'est pas un filtre réalisable en temps réel, d'où la conception FIR qui suit.

## 3. Conception du filtre FIR par fenêtre de Kaiser

### Principe

Un filtre FIR (*Finite Impulse Response*, à réponse impulsionnelle finie) calcule chaque échantillon de sortie comme une somme pondérée des $M+1$ derniers échantillons d'entrée :

$$y[n] = \sum_{k=0}^{M} h[k] \, x[n-k]$$

La méthode de la fenêtre consiste à partir de la réponse impulsionnelle d'un **passe-bas idéal**, infinie, puis à la tronquer « en douceur » par une fenêtre, ici celle de Kaiser.

**Passe-bas idéal.** On veut $H(f) = 1$ pour $|f| \le f_c$ et $0$ au-delà. Par transformée de Fourier inverse puis discrétisation à $F_s$ :

$$h_d[n] = \frac{2 f_c}{F_s} \, \mathrm{sinc}\!\left(\frac{2 f_c \, n}{F_s}\right)$$

La fréquence de coupure est prise au milieu de la bande de transition : $f_c = \dfrac{f_{pass} + f_{stop}}{2}$.

**Fenêtre de Kaiser**, pour $-M/2 \le n \le M/2$, où $I_0$ est la fonction de Bessel modifiée de première espèce d'ordre 0 :

$$w[n] = \frac{I_0\!\left(\beta \sqrt{1 - (2n/M)^2}\right)}{I_0(\beta)}$$

La réponse impulsionnelle finale est le produit des deux : $h[n] = h_d[n] \cdot w[n]$.

### Calcul des paramètres

Les formules empiriques de Kaiser donnent l'ordre $M$ et le paramètre de forme $\beta$ à partir de la tolérance $\delta$ et de la largeur de transition :

| Grandeur | Formule | Valeur |
| :--- | :--- | :--- |
| Atténuation visée | $A = -20 \log_{10}(\delta)$ | **58,4 dB** |
| Paramètre de forme (cas $A > 50$) | $\beta = 0{,}1102\,(A - 8{,}7)$ | **5,48** |
| Largeur de transition | $\Delta f = f_{stop} - f_{pass}$ | **4 kHz** |
| Ordre du filtre | $M = \left\lceil \dfrac{A - 8}{2{,}285 \cdot 2\pi \Delta f / F_s} \right\rceil$ | **43**, soit **44 coefficients** |
| Fréquence de coupure | $f_c = (f_{pass} + f_{stop})/2$ | **9,8 kHz** |

### Réponse impulsionnelle obtenue

<p align="center">
<img width="900" src="media/figures/02_reponse_impulsionnelle.png" alt="Réponse impulsionnelle du filtre" />
</p>

- **En temps** : on retrouve un sinus cardinal, adouci sur les bords par la fenêtre de Kaiser. Les coefficients sont symétriques, ce qui garantit une **phase linéaire** : toutes les fréquences sont retardées de la même durée, donc la voix n'est pas déformée.
- **En module** : gain unitaire jusqu'à environ 7,8 kHz, transition, puis bande coupée au-delà de 11,8 kHz.
- **En phase** (en radians) : l'aspect en « dents de scie » vient du repliement de la phase entre −π et π par la fonction `angle()`. En bande passante, la phase est linéaire.

## 4. Filtrage par convolution

Le signal bruité est filtré en le convoluant avec $h[n]$ (`conv` de MATLAB) :

<p align="center">
<img width="900" src="media/figures/04_temps_avant_apres.png" alt="Avant / après filtrage, domaine temporel" />
</p>

<p align="center">
<img width="900" src="media/figures/05_frequence_avant_apres.png" alt="Avant / après filtrage, domaine fréquentiel" />
</p>

Le plateau de bruit au-delà de 11,8 kHz a disparu, et le signal filtré retrouve l'allure de l'enregistrement original. En échelle logarithmique, on voit directement la « signature » de la réponse du filtre sur le spectre du signal filtré, avec la bande de transition et les lobes de la bande coupée :

<p align="center">
<img width="900" src="media/figures/03_spectre_filtre_dB.png" alt="Spectre du signal filtré en dB" />
</p>

## 5. Spectrogramme

Tâche complémentaire : tracer le module en fonction de la fréquence **et** du temps (`mesh`, fenêtres de 1 000 échantillons sans recouvrement). Le sujet demandait une vue de dessus (`view(0,90)`). La vue en perspective ci-dessous est plus parlante, car elle montre aussi l'amplitude.

L'axe des fréquences couvre tout le spectre de la FFT, de 0 à $F_s$ = 48 kHz, symétrique autour de 24 kHz :
- **la voix** forme les pics des deux bords (sous ~5 kHz, et son image miroir au-dessus de 43 kHz), qui suivent les syllabes au fil du temps ;
- **le bruit** forme un « tapis » uniforme et permanent de 11,8 à 24 kHz, prolongé par son image miroir jusqu'à 36,2 kHz.

<p align="center">
<img width="900" src="media/figures/06_spectrogramme_mesh.png" alt="Spectrogramme" />
</p>

## 6. Structure du filtre

Le filtre est réalisé en **forme directe** : une ligne de retards $z^{-1}$, une multiplication par coefficient, puis la somme :

<p align="center">
<img width="700" src="media/rapport/schema_flot_FIR.png" alt="Schéma de flot du filtre FIR" />
</p>

$$y[n] = h[0]\,x[n] + h[1]\,x[n-1] + \dots + h[M]\,x[n-M]$$

## Résultats et analyse critique

J'ai vérifié les performances du filtre en recalculant sa réponse fréquentielle :

| Critère | Objectif | Obtenu |
| :--- | :--- | :--- |
| Ondulation en bande passante (≤ 7,8 kHz) | $\delta = 0{,}0012$ (≈ ±0,01 dB) | **±0,01 dB** |
| Atténuation en bande coupée (≥ 11,8 kHz) | 58,4 dB | **≥ 57,5 dB** |
| Atténuation à 20 kHz | — | ≈ 79 dB |
| Énergie au-delà de 11,8 kHz | 27 % avant filtrage | **≈ 0 %** après filtrage |

À l'écoute, le sifflement a disparu. Le timbre de la voix reste très légèrement différent de l'original : la bande au-delà de 11,8 kHz est entièrement supprimée, et avec elle le peu de contenu aigu de la voix qui s'y trouvait.

**Limites et pistes d'amélioration :**
- **Atténuation légèrement inférieure à la cible** (57,5 dB au lieu de 58,4 dB) : les formules de Kaiser sont empiriques. Augmenter l'ordre de quelques coefficients suffirait à tenir la spécification avec une marge.
- **Fréquence de passage** : le script utilise $f_{pass}$ = 7 800 Hz, arrondi de la valeur imposée de 7 780 Hz. L'effet est négligeable : le gain à 7 780 Hz est inférieur à 0,01 dB.
- **Longueur du signal filtré** : la convolution est faite avec l'option `'same'` pour garder la même longueur que l'entrée, alors que la convolution complète donne $N + M$ échantillons, comme le rappelle le sujet.
- **Structure plus efficace** : les coefficients étant symétriques ($h[k] = h[M-k]$), on peut additionner les échantillons deux à deux avant de multiplier (forme directe à phase linéaire). On divise ainsi par deux le nombre de multiplications : 22 au lieu de 44.
- **Comparaison** : il serait intéressant de comparer ce filtre à `fir1`/`kaiser` de MATLAB et à un filtre IIR, par exemple un elliptique, d'ordre bien plus faible mais à phase non linéaire.

Le rapport rendu pour le cours, avec la démonstration complète, est dans [`rapport/`](rapport/).

## Lancer le projet

Avec MATLAB, sans boîte à outils particulière, depuis le dossier `src/` :

```matlab
KIE3007_FIR_Kaiser      % exécute toute la chaîne en une fois (joue le son filtré)
export_figures          % idem sans le son, et exporte les figures dans media/figures
```

Le script lit les fichiers audio dans `data/` et y écrit `23102273_filtered.wav`.

## Structure du dépôt

```
├── src/
│   ├── KIE3007_FIR_Kaiser.m   # script complet : analyse, conception du filtre, filtrage, tracés
│   ├── export_figures.m       # régénère les figures du README
│   └── tools_nosound/         # remplace sound() pendant l'export
├── data/                      # enregistrement original, signal bruité, paramètres, signal filtré
├── media/
│   ├── figures/               # figures MATLAB
│   └── rapport/               # schéma de flot extrait du rapport
└── rapport/                   # rapport rendu pour le cours
```

## Le cours KIE3007

Ce projet clôturait un cours de traitement du signal numérique dont le programme couvrait :

signaux à temps discret · systèmes à temps discret · systèmes linéaires invariants (LTI) · transformée en Z et transformée en Z inverse · représentation spectrale des signaux discrets · transformée de Fourier à temps discret (DTFT) et ses propriétés · transformée de Fourier discrète (DFT) · filtres numériques · **conception de filtres FIR** · conception de filtres IIR.

## Outils

MATLAB · Word (rapport)
