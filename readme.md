Github repo for Hunter Louscher and Raj Bhandari's Advanced Solid State final project.

### Contents:
* Go to [the theory page (link)](theory.md) to review the derivations. (Incomplete)
* We will demonstrate our scripts and plots in action with [this demo jupyter notebook (link)](demo.ipynb).
* If you just want the figures, they will go in a folder which will be linked to later.

### Github Cloning Directions
This project uses [uv](https://astral.sh) to manage Python versions and dependencies. In whatever IDE you use, open the terminal and copy-paste the commands below.

1. **Install `uv`** (if you haven't already):
   - **Windows (PowerShell):**
     ```powershell
     powershell -ExecutionPolicy ByPass -c "irm https://astral.sh | iex"
     ```
   - **macOS / Linux:**
     ```bash
     curl -LsSf https://astral.sh | sh
     ```

2. **Clone the repository:**
   ```bash
   git clone https://github.com/louscher-hunter/Josephson-Junction-Tight-Binding-Model
   cd Josephson-Junction-Tight-Binding-Model
   ```

3. **Install dependencies:**
   ```bash
   uv sync
   ```
   *This automatically creates a `.venv` folder, installs the required Python version, and installs all project dependencies.*

4. **Run the project:**
   ```bash
   uv run main.py
   ```