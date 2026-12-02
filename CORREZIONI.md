# Correzioni al modello EHRS: confronto prima / dopo

Caso eseguito: `EHRS/main.py`, potenza 33,6 kW, T piscina 100 °C, filling ratio 0,49 (massa obiettivo 12,25 kg). Dati sperimentali: prova #03, 34 kW, FR 0,49 (`EHRS exp data_#03_34kW_0.49FR.xlsm`).

## Correzioni

| # | Dove | Problema | Correzione |
|---|------|----------|------------|
| 1 | `components.py`, condensatore (Dittus-Boelter, Shah) | `Re*0.8`, `Pr*0.4`, `x*0.76`… invece degli esponenti | `**` |
| 2 | `components.py`, gomiti e sifone | `getattr(dict, ...)` restituiva sempre i valori di default (ρ_l = 820, ρ_v = 14, μ costanti) | lettura dal dizionario delle proprietà IAPWS |
| 3 | `components.py`, orifizio | coefficiente di Fanning 0,046·Re^-0,2 in una formula di Darcy (attrito ×1/4) | 0,184·Re^-0,2 (Darcy, McAdams) |
| 4 | `components.py`, gomiti e sifone | φ² omogeneo applicato a una pressione dinamica già calcolata con ρ_mix: effetto bifase contato due volte | φ² applicato a G²/(2ρ_l) |
| 5 | `components.py`, gomiti | soglia laminare/turbolento a Re = 1000 | 2300, come negli altri componenti |
| 6 | `main.py`, gomiti 3 e 4 | calcolati in salita (`Angle=90`) sul lato in discesa | `Angle=-90`; il segno del dislivello ora segue l'angolo |
| 7 | `main.py`, risolutore | `ftol=1e-4`, nessuna scala delle incognite, nessun controllo che i residui siano nulli | tolleranze 1e-10, `x_scale`, avviso se l'anello non chiude |
| 8 | `components.py`, condensatore e 3 downcomer | massa calcolata come media delle densità di ingresso e uscita: salto di circa 1,75 kg appena l'uscita del condensatore contiene un po' di vapore | massa integrata nodo per nodo, come negli altri componenti |
| 9 | `components.py`, condensatore | nel nodo in cui la condensazione termina, il coefficiente di scambio cambia di colpo (×12 Shah oppure ×3 Dittus-Boelter): l'entalpia d'uscita salta di circa 5,7 kJ/kg quando la fine della condensazione si sposta di un nodo | il nodo è diviso nel punto di liquido saturo: la prima parte condensa, la parte restante è liquido sottoraffreddato |

## Risultati

| | Portata [kg/s] | P ingresso [kPa] | h ingresso [kJ/kg] | Residuo P [kPa] | Residuo h [kJ/kg] | Residuo massa [kg] |
|---|---|---|---|---|---|---|
| Originale | 0,03847 | 1670,8 | 702,6 | −0,46 | −4,15 | 0,55 |
| Correzioni 1–7 | 0,03667 | 1528,2 | 692,5 | −0,23 | −0,72 | 0,47 |
| Correzioni 1–8 | 0,03894 | 1605,0 | 697,1 | −0,11 | −0,13 | 0,16 |
| **Correzioni 1–9** | **0,03658** | **1523,9** | **690,4** | **0** | **0** | **0** |

Solo con tutte le correzioni l'anello chiude: i tre residui si annullano e `main.py` stampa "Loop closure: OK". Gli stati delle righe precedenti non sono soluzioni stazionarie, ma compromessi ai minimi quadrati.

## Perché l'anello non chiudeva

Le equazioni del modello erano corrette, ma i residui avevano due salti, e nessun valore delle incognite poteva annullarli.

1. **Massa** (correzione 8): se l'uscita del condensatore conteneva anche solo l'1 % di vapore, la sua densità omogenea scendeva da circa 880 a circa 350 kg/m³. Con il calcolo a media tra ingresso e uscita, la massa di condensatore e downcomer A crollava di circa 1,75 kg. Integrata nodo per nodo, la massa diventa una funzione continua e crescente della pressione:

   | P [kPa] (P e h chiusi) | 1300 | 1400 | 1500 | 1605 | 1700 |
   |---|---|---|---|---|---|
   | Massa − obiettivo [kg] | −0,49 | −0,24 | −0,03 | +0,16 | +0,38 |

2. **Entalpia** (correzione 9): con la marcia esplicita, il nodo in cui termina la condensazione usava per intero il coefficiente di condensazione oppure quello del liquido sottoraffreddato, circa 4 volte più basso. Spostando di un nodo (2 cm) la fine della condensazione, l'entalpia d'uscita saltava di circa 5,7 kJ/kg, cioè circa 210 W.

## Confronto con la prova sperimentale #03

| | Portata [kg/s] | P ingresso SG [kPa] | T ingresso SG [°C] |
|---|---|---|---|
| Sperimentale | 0,0443 | 1628,7 | 164,5 |
| Codice originale (non chiuso) | 0,0385 (−13 %) | 1670,8 | — |
| Codice corretto (chiuso) | 0,0366 (−17 %) | 1523,9 | 163,3 |

La temperatura d'ingresso è riprodotta entro 1,2 °C. La portata è sottostimata del 17 % e la pressione di circa 105 kPa. I fattori di taratura (1,8 sull'elica, ×12 e ×3 sul condensatore, U delle perdite) erano stati scelti sul codice con i bug, quindi vanno ritarati.

## Prova #29: FR 0,31, flusso oscillante

Il modello è stato eseguito partendo dalle condizioni sperimentali di ciascuna prova, con il filling ratio corrispondente.

| Prova | FR | | Portata [kg/s] | P ingresso [kPa] | T ingresso [°C] | Anello chiuso? |
|---|---|---|---|---|---|---|
| #03 | 0,49 | sperimentale | 0,0443 | 1628,7 | 164,5 | |
| | | modello | 0,0366 (−17 %) | 1523,9 | 163,3 | sì |
| #29 | 0,31 | sperimentale | 0,0429 | 1259,4 | 184,6 | |
| | | modello | 0,0143 (−67 %) | 1067,4 | 155,3 | no (+0,27 kg di massa) |

A FR 0,31 il modello non può dare un risultato corretto, per tre motivi:

1. **Non può contenere così poca acqua.** La massa obiettivo è 7,75 kg. Il tratto orizzontale del downcomer e il downcomer B da soli contengono circa 5,3 kg di liquido, e alle condizioni misurate il modello conterrebbe in tutto 10,3 kg. Nel modello ogni tubo è sempre pieno di fluido che scorre, quindi non può esserci un pelo libero con vapore sopra (nel downcomer o nel condensatore). Per far quadrare la massa, il risolutore abbassa la portata fino a vaporizzare tutto: esce vapore surriscaldato dal generatore di vapore e il condensatore non riesce a condensarlo tutto. Il risultato non ha senso fisico.
2. **La prova non è stazionaria.** Il file la segnala come "SWINGING": le cadute di pressione nel generatore di vapore oscillano con deviazioni standard paragonabili alle medie, e la pressione d'ingresso oscilla di ±17 kPa.
3. **L'acqua entra quasi bollente.** All'ingresso del generatore di vapore è 5,5 K sotto la saturazione, contro i 38 K della prova #03, quindi il punto d'inizio dell'ebollizione è molto sensibile a piccoli errori.

Per rappresentare questa prova servirebbero almeno un livello libero nel downcomer o nel condensatore e, per le oscillazioni, un modello transitorio.

## Scelte di modellazione mantenute

- **Tratti trascurati**: il modello non include il collettore superiore (D 0,0381 m, L 1,1 m), i gomiti dopo il condensatore (3 m) né i gomiti con valvola prima dell'ingresso (2,1 m). È una scelta voluta: sono tratti costosi da modellare e con un contributo piccolo. Insieme valgono circa 3 L, contro i 24,2 L del modello.
- **Volume di riferimento**: la massa obiettivo usa `TARGET_VOLUME = 0.025` m³.

## Non modificato

- Fattori di taratura: elica 1,8, condensatore ×12 (condensazione) e ×3 (liquido sottoraffreddato), U delle perdite termiche. Andrebbero ritarati, su dati diversi da quelli di validazione.
- Coefficiente 0,096·Re^-0,25 del collettore d'ingresso: non corrisponde a una correlazione standard, ma non so da dove venga.
- Pendenza 0,05 in `get_variable_U_loss` (il commento dice 0,1): non so quale dei due valori sia giusto.
- Restano spigoli nei residui (soglie su x = 0,001, Re = 2300 e clamp), ma senza salti: il risolutore converge.
