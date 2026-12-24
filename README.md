# Suivi tétées

Appli web d'une seule page pour noter tétées (sein G/D, chrono avec pause), couches, poids (avec la balance),
biberons, vitamine D, bains et visites. Aucun compte, aucun serveur : les données restent dans le navigateur du
téléphone (localStorage). Export et import CSV.

## Écran Analyse (📊)

Calculé sur le téléphone à chaque ouverture (`analyse.js`) :

- **Poids** comparé aux courbes OMS (poids pour l'âge, filles), prise de poids estimée par un modèle linéaire
  gaussien bayésien (erreur de pesée, biais propre à chaque balance, a priori = vitesse du couloir de naissance).
- **Lait bu** déduit du poids par le bilan d'énergie FAO/OMS/ONU 2004, et débit par minute de succion.
- **Tétées** par jour (repère : au moins 8) et **succion effective** (70 % du temps chronométré, bornes à 90 %).
- **Selles notées** (borne basse : la saisie est incomplète) et **test de cohérence** poids / selles.

Les rappels (vitamine D, bain, pesée) et les repères apparaissent dans une carte discrète en haut de l'accueil,
seulement quand c'est utile. Estimations statistiques, pas un avis médical.

Un rappel se balaie sur le côté pour le reporter : vitamine D au créneau suivant (10 h, 14 h, 18 h), bain et pesée
au lendemain matin. Le toucher enregistre la vitamine D ou le bain.

Sein conseillé : l'autre que le dernier, sauf si un sein a nettement moins tété sur 24 h glissantes (au-delà de 60/40).

Réglages (menu ⋯) : date et poids de naissance, heure du rappel de vitamine D (10 h), bains tous les 4 jours.

## Sur le téléphone

- Ouvrir `https://pierebean.github.io/tetees/`, puis **Ajouter à l'écran d'accueil**.
- Exporter le CSV régulièrement (pastille sur ⋯ après 3 jours sans export).
- Deux téléphones : exporter le CSV de l'un et l'**importer** sur l'autre (doublons écartés grâce à `id`).

## Format CSV

Séparateur `;`, UTF-8 avec BOM, virgule décimale.

| colonne | contenu |
|---|---|
| date, heure | heure locale du téléphone |
| horodatage_utc | ISO 8601 en UTC (référence pour l'import) |
| type | `tetee`, `couche`, `poids`, `biberon`, `vitamine`, `bain`, `visite` |
| sein | `G` / `D` |
| duree_min, pause_min | minutes de tétée (pauses exclues) et de pause |
| pipi, caca | `1` / `0` ; pipi vide = inconnu (couche de caca) |
| poids_g, plus_moins_g, balance | grammes, précision (bornes à 90 %, vide = ± 76 g), nom de la balance |
| ml | volume du biberon |
| nb_personnes | visites |
| note, id | texte libre, identifiant unique |

Les CSV de la première version (sans colonne `ml`) restent importables.
