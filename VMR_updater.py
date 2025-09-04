import pandas as pd
from Bio import Entrez
import os

Entrez.email = "rafass2003@gmail.com"
Entrez.api_key = "511ef882e71fdff1e01eaaa3177e47c43e09" 


def txid(family):
    handle = Entrez.esearch(db="taxonomy", term=family)
    record = Entrez.read(handle)
    handle.close()
    return str(record["IdList"][0]) if record["IdList"] else None

def baltimore(Genome):
    if Genome == "dsDNA":
        return "I"
    elif Genome in ["ssDNA", "ssDNA(+/-)", "ssDNA(-)", "ssDNA(+)"]:
        return "II"
    elif Genome == "dsRNA":
        return "III"
    elif Genome == "ssRNA(+)":
        return "IV"
    elif Genome == "ssRNA(-)":
        return "V"
    elif Genome in ["ssRNA", "ssRNA(+/-)"]:
        return "IV/V"
    elif Genome == "ssRNA-RT":
        return "VI"
    elif Genome == "dsDNA-RT":
        return "VII"
    else:
        return ""

# Lendo os CSVs
csv_vmr = pd.read_csv("tabelas_VMR/VMR_MSL40.v1.20250307.csv", delimiter=";")
csv_term = pd.DataFrame(pd.read_csv("tabelas_termos/Eukaryotic_viruses.csv", delimiter=";"))

# Lista de famílias únicas do VMR
fam_list = csv_vmr["Family"].dropna().unique().tolist()

# 🔹 Filtrar apenas eucariotas já existentes
csv_term_euk = csv_term[~csv_term["Natural hosts and features"].str.lower().str.contains("archaea|bacteria", na=False)]

# Copiar apenas eucariotas para começar a tabela final
new_csv_term = csv_term_euk.copy()

# Famílias já existentes (apenas eucariotas)
existing_families = set(new_csv_term["Name"].astype(str).tolist())

missing_families_names_eukaryote = []
missing_families_names_prokaryote = []
new_rows_eukaryote = []

for fam in fam_list:
    family_info = csv_vmr[csv_vmr["Family"] == fam].iloc[0] if len(csv_vmr[csv_vmr["Family"] == fam]) > 0 else None
    host = str(family_info.get("Host source", "")).lower()
    
    if host in ["archaea", "bacteria"]:
        missing_families_names_prokaryote.append(fam)
        continue  # ❌ ignora procariontes
    else:
        missing_families_names_eukaryote.append(fam)

    # Verificar se já existe
    family_found = fam in existing_families

    if not family_found and family_info is not None:
        balt = baltimore(family_info.get("Genome", ""))
        tax_id = txid(fam)

        new_row = {col: "" for col in csv_term.columns}
        new_row["Name"] = fam
        new_row["Genome"] = family_info.get("Genome", "")
        parent = family_info.get("Class", "")
        new_row["Parent"] = f"{parent} class" if parent else ""
        new_row["Baltimore Group"] = balt
        new_row["tax_id"] = tax_id if tax_id else ""
        new_row["Natural hosts and features"] = f"infect {family_info.get('Host source', '')}"

        new_rows_eukaryote.append(new_row)

# Adicionar apenas novas eucariotas
for family_data in new_rows_eukaryote:
    new_csv_term = pd.concat([new_csv_term, pd.DataFrame([family_data])], ignore_index=True)

# Ordenar
new_csv_term = new_csv_term.sort_values(by="Name").reset_index(drop=True)

print("Famílias eucariotas faltantes:", missing_families_names_eukaryote)
print("Famílias procariontes ignoradas:", missing_families_names_prokaryote)
print(f"Total de famílias adicionadas: {len(new_rows_eukaryote)}")
print(f"DataFrame resultante (só eucariotas) tem {len(new_csv_term)} linhas")

# Garantir diretório de saída
os.makedirs("que_caralho", exist_ok=True)

new_csv_term.to_csv("que_caralho/one_VMRup_Families_minionDB-VMR40_agosto_2025.csv", sep=";", index=False)
print("Arquivo salvo com sucesso!")
