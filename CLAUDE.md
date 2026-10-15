# G2ELin

Open-access power-system linearization and EMT simulation tool (small-signal stability with high shares of inverter-based resources). Two implementations:

- `matlab/`: the original MATLAB/Simulink model library and modal-analysis toolbox.
- `python/`: the Python port (`g2elin_core`) plus a FastAPI backend and web interface (`g2elin_api`).

Manual: https://fkelada-g2elin-docs.static.hf.space. Python layout: `python/README.md`.

## Commands (run from `python/`)

| Command | What it does |
|---|---|
| `py -m venv .venv` then `pip install -e ".[dev,api]"` | Set up (core + API + tests) |
| `.venv\Scripts\python.exe -m uvicorn g2elin_api.main:app --port 8000` | Web app on http://127.0.0.1:8000 |
| `.venv\Scripts\python.exe -m pytest -q` | Test suite (`tests/golden/` holds the MATLAB regression fixtures) |
| `python tools/build_docs.py` | Build the manual |
| `python tools/check_docs_facts.py` | Check the numbers stated in the manual against the code |

## Running locally

- A background server starts at Windows login through `local/g2elin.vbs` (port 8000). `local/` is a personal launcher and isn't in the repo. Stop it with `local/stop-g2elin.bat`.
- That server runs from **this working copy**: switching branches changes the code it serves. Restart it after switching.
- The editable install (`pip install -e`) points `g2elin_core` at `python/src`.

## Rules

- `Library_V5_2024/` (~6 GB of MATLAB working files), `Documentation/` and `networks_saved/` are local only: they're in `.gitignore`, keep them out of git.
- Keep MATLAB parity: `tests/test_matlab_parity.py` and the golden fixtures must keep passing. Update a fixture only when the MATLAB reference itself changes.
- Deployment: Render (`render.yaml`, Docker from `python/`). The docs are on a Hugging Face static Space (`python/tools/deploy_docs_space.py`).
- Omega-Lab reads G2ELin data and uses this venv (`../../G2ELin/python/.venv`): keep the folder name and location.
