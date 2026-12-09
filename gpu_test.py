import torch
import torch_directml
from ase.io import read, write
from ase.optimize import LBFGS
from mace.calculators import mace_mp

# Vynutíme float32 přesnost (DirectML nepodporuje float64)
torch.set_default_dtype(torch.float32)

# 1. Inicializace grafiky RX 6800 XT
dml_device = torch_directml.device()
print(f"[INFO] Připravena AMD grafika přes DirectML: {dml_device}")

# 2. TRIK: Načtení modelu nejprve na procesor (obejde chybu Microsoftu)
print("[INFO] Načítám MACE model do operační paměti...")
macenet = mace_mp(model="medium", default_dtype="float32", device="cpu")

# 3. Ruční přesun výpočetní sítě do grafické karty
print("[INFO] Přesouvám model na RX 6800 XT...")
for model in macenet.models:
    model.to(dml_device)

# Řekneme kalkulátoru, aby odteď posílal data o atomech na grafiku
macenet.device = torch.device(dml_device)

# 4. Práce se vzorkem a výpočet
atoms = read("sample.xyz")
atoms.calc = macenet

print("[INFO] Začínám relaxaci na grafice...")
optimizer = LBFGS(atoms, trajectory='relaxace.traj')
optimizer.run(fmax=0.250)

write("zrelaxovany_vzorek_MLIP.xyz", atoms)
print("[INFO] Hotovo!")