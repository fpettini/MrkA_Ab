# 3 – Complesso MrkA–Fab e MrkA libera

Struttura X-ray del complesso con il Fab completato (catena intera, S–S intercatena L214–H220), MrkA libera
dalla stessa struttura. amber19sb.ff + OPC (GROMACS 2026), 298 K, KCl 0.2 M, 7 acque a ponte + 12 interne.
Produzione a 2 fs (HMR 1): complesso 5 × 500 ns, libero 10 × 1 µs, a tratti alternati (06, `TURNI=alternati`).

```
preparazione/  01_ricostruisci_fab ─► 01b_acque_interne ─► 02_prepara_sistemi (+02a_aiuto)
               ─► controlli_ff/04, 04b, 04c (GROMACS = OpenMM)  ─► densita/ (OPC+KCl vs OpenMM)
produzione/    03_test_velocita ─► 05_equil_s1_s4 (+05a) ─► 07_test_deriva (2/3/4 fs) ─► 06_repliche
analisi/       08_verifica_numerazione ─► 09_estrai (gmx) ─► 10_serie ─► 11_controlli
               ─► 12 scopo 1 (contatti), 13 scopo 2 (epitopo), 14 scopo 3 (RMSF) ─► 15_figure; 16_verifica_immagini (gmx mindist -pi); 17_cerniera (diagnostica Fv-core, non criterio)
               (criteri fissati il 2 nov 2026, vedi analisi/README.md)
```

## Commenti superati negli script (nota del 15 nov 2026)

Tre commenti descrivono una versione precedente del protocollo. Gli script non si cambiano, perché i loro hash sono
registrati; vale quello che segue.

| File | Riga | Il commento dice | Vale |
|---|---|---|---|
| `produzione/mdp/md.mdp.in` | 1 | 4 fs con HMR approvato il 31 ott 2026 | 2 fs, HMR 1: il 4 fs è stato scartato il 2 nov 2026 (test 07, proteina 2–5 K sopra il solvente) |
| `produzione/mdp/md.mdp.in` | 4 e 7 | un fotogramma ogni 50 ps | un fotogramma ogni 100 ps (`06_repliche.sh`, DT=2: NSTX=50000) |
| `preparazione/02_prepara_sistemi.sh` | 3 | amber14sb e TIP3P | amber19sb.ff (ff19SB) e OPC, scelti il 31 ott 2026 |

Da depositare con le traiettorie: i log di `mdrun` di ogni replica (avvisi LINCS sull'intera produzione, deriva
dell'energia conservata, velocità in ns al giorno). I testi rimandano a questi log e non li riassumono.
