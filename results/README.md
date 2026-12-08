# Top 20 parameter sets

The 20 starts with the lowest training cost out of the 500 CMA-ES starts in each
group, which are the parameter sets analyzed in the paper.

| File | Channel | Model | Dataset |
| --- | --- | --- | --- |
| `top20/ina_base.csv` | INa | `models/1991-ina.txt` | `datasets/EINaTrueTau-Base-Split_SD` |
| `top20/ina_interp.csv` | INa | `models/1991-ina.txt` | `datasets/EINaTrueTau-Interp-Split_SD` |
| `top20/ito_base.csv` | Ito | `models/111-ito.txt` | `datasets/ItoDataset-Base-Split_SD` |
| `top20/ito_interp.csv` | Ito | `models/111-ito.txt` | `datasets/ItoDataset-Interp-Split_SD` |

Each CSV has one row per start, ranked by training cost. `train_sse` and
`val_sse` are the weighted costs the objective returns. `train_rmse` and
`val_rmse` are `sqrt(SSE / n_points)`, where `n_points` counts every scored row,
including the single time-to-peak row in training (INa base 43/9, INa interp
81/18, Ito base 41/8, Ito interp 77/16).

The 48 parameter columns are in the order the objective reads them: an `(a, b)`
pair for each of the 11 states, an `(a, b)` pair for each of the 12 edges in the
order listed in the model file, then the shared voltage parameters `w1` and
`w2`. State 0 is the open state.

The same sets are also stored one file per start under `top20/<group>/`, in the
result-file format `optimize.py` writes (training cost on line 1, parameter
vector on line 2), so any of them can be rescored directly:

```bash
python3 evaluate.py --dataset datasets/EINaTrueTau-Interp-Split_SD --model models/1991-ina.txt \
    --params results/top20/ina_interp/<start_id>.txt
```
