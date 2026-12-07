import re
import streamlit as st
import pandas as pd
import networkx as nx
import plotly.graph_objects as go
from collections import Counter
from bioservices import KEGG
import concurrent.futures
import base64
from pathlib import Path
import numpy as np
from scipy.stats import hypergeom
from scipy.cluster.hierarchy import linkage, leaves_list
from scipy.spatial.distance import squareform


st.set_page_config(
    page_title="OncoNet Explorer",
    layout="wide"
)

st.title("OncoNet Explorer")
st.write(
    "Integrated visualization of cancer, natural product, "
    "and pharmaceutical pathway-gene associations."
)


ICON_NAMES = [
    "Gene Cards",
    "NCBI",
    "ENSEMBL",
    "KEGG",
    "GEO"
]

ICONS_DIR = Path(__file__).parent / "Icons"


@st.cache_data
def load_icons_b64():
    icon_map = {}

    for name in ICON_NAMES:
        fp = ICONS_DIR / f"{name}.png"

        if fp.is_file():
            with open(fp, "rb") as f:
                b64 = base64.b64encode(f.read()).decode("utf-8")
                icon_map[name] = f"data:image/png;base64,{b64}"
        else:
            icon_map[name] = None

    return icon_map


ICON_B64 = load_icons_b64()


@st.cache_data
def get_all_kegg_pathways():
    k = KEGG()

    pathways_raw = k.list("pathway/hsa")

    pathways = {}

    for line in pathways_raw.strip().split("\n"):
        parts = line.split("\t")

        if len(parts) != 2:
            continue

        pid, name_desc = parts

        name = name_desc.split(" - ")[0]

        pathways[name] = pid.replace("path:", "")

    return pathways


@st.cache_data
def get_genes_from_pathway(pathway_id: str):

    k = KEGG()

    genes = set()

    try:
        data = k.get(pathway_id)

        if not isinstance(data, str) or not data.strip():
            raise ValueError("KEGG returned no pathway record")

        parsed = k.parse(data)

        if "GENE" not in parsed:
            return set()

        gene_data = parsed["GENE"]

        if isinstance(gene_data, dict):

            for description in gene_data.values():

                symbol = description.split(";")[0].strip()

                if symbol:
                    genes.add(symbol)

        elif isinstance(gene_data, list):

            for entry in gene_data:

                parts = entry.split()

                if len(parts) > 1:

                    symbol = parts[1].replace(";", "").strip()

                    if symbol:
                        genes.add(symbol)

        return genes

    except Exception as e:
        raise RuntimeError(f"Cannot retrieve or parse pathway {pathway_id}: {e}") from e


@st.cache_data(ttl=86400)
def get_pathway_gene_links():
    raw = KEGG().link("pathway", "hsa")
    if not isinstance(raw, str) or not raw.strip():
        raise RuntimeError("KEGG returned no gene-pathway links")
    links = {}
    for line in raw.strip().splitlines():
        parts = line.split("\t")
        if len(parts) != 2:
            continue
        gene, pid = parts
        links.setdefault(pid.replace("path:", ""), set()).add(gene)
    return links


@st.cache_data(ttl=86400)
def gene_universe_size():
    return len(set().union(*get_pathway_gene_links().values()))


def bh_adjust(pvalues):
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    ranked = p[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.empty(n)
    adjusted[order] = np.minimum(ranked, 1.0)
    return adjusted


def overlap_stats(set_a, set_b, universe_size):
    k = len(set_a & set_b)
    n = len(set_a)
    m = len(set_b)
    expected = n * m / universe_size if universe_size else 0.0
    p = float(hypergeom.sf(k - 1, universe_size, m, n)) if k and n and m and universe_size else 1.0
    return {"shared": k, "expected": expected,
            "fold": k / expected if expected else 0.0,
            "p": p,
            "cosine": k / (n * m) ** 0.5 if n and m else 0.0}


def classical_mds(dist, dims):
    n = dist.shape[0]
    centering = np.eye(n) - np.ones((n, n)) / n
    b = -0.5 * centering @ (dist ** 2) @ centering
    values, vectors = np.linalg.eigh(b)
    order = np.argsort(values)[::-1]
    values = np.clip(values[order], 0, None)
    vectors = vectors[:, order]
    coords = vectors[:, :dims] * np.sqrt(values[:dims])
    explained = float(values[:dims].sum() / values.sum()) if values.sum() else 0.0
    return coords, explained


def smacof_refine(dist, init, iterations=300, tol=1e-6):
    coords = init.copy()
    n = len(dist)
    previous = np.inf
    for _ in range(iterations):
        embedded = np.sqrt(((coords[:, None, :] - coords[None, :, :]) ** 2).sum(-1))
        embedded[embedded == 0] = 1e-12
        b = -dist / embedded
        np.fill_diagonal(b, 0)
        b[np.diag_indices(n)] = -b.sum(axis=1)
        coords = b @ coords / n
        current = kruskal_stress(dist, coords)
        if previous - current < tol:
            break
        previous = current
    return coords


def kruskal_stress(dist, coords):
    embedded = np.sqrt(((coords[:, None, :] - coords[None, :, :]) ** 2).sum(-1))
    upper = np.triu_indices(len(dist), 1)
    return float(np.sqrt(((dist[upper] - embedded[upper]) ** 2).sum() / (dist[upper] ** 2).sum()))


def generate_url_links(gene_name: str):

    return {
        "GeneCards_URL":
            f"https://www.genecards.org/Search/Keyword?queryString={gene_name}",

        "NCBI_URL":
            f"https://www.ncbi.nlm.nih.gov/gene/?term={gene_name}",

        "ENSEMBL_URL":
            f"https://useast.ensembl.org/Search/Results?q={gene_name}",

        "GEO_URL":
            f"https://www.ncbi.nlm.nih.gov/gds/?term={gene_name}"
    }


def generate_icon_links(gene_name: str):

    urls = {

        "Gene Cards":
            f"https://www.genecards.org/Search/Keyword?queryString={gene_name}",

        "NCBI":
            f"https://www.ncbi.nlm.nih.gov/gene/?term={gene_name}",

        "ENSEMBL":
            f"https://useast.ensembl.org/Search/Results?q={gene_name}",

        "GEO":
            f"https://www.ncbi.nlm.nih.gov/gds/?term={gene_name}"
    }

    html = {}

    for db, url in urls.items():

        b64src = ICON_B64.get(db)

        if b64src:

            html[db] = (
                f'<a href="{url}" target="_blank">'
                f'<img src="{b64src}" width="24" height="24" '
                f'style="margin:2px; border-radius:4px; '
                f'border:1px solid #ccc;">'
                f'</a>'
            )

        else:

            html[db] = (
                f'<a href="{url}" target="_blank">{db}</a>'
            )

    return html


all_paths = get_all_kegg_pathways()

st.sidebar.header("Select Pathways for Comparison")


CANCER_KEYWORDS = [
    "cancer",
    "glioma",
    "leukemia",
    "lymphoma",
    "melanoma",
    "gastric",
    "colorectal",
    "prostate",
    "breast",
    "carcinoma",
    "sarcoma",
    "myeloma"
]


CHEMOTHERAPY_PATHWAYS = {
    "Platinum drug resistance": "hsa01524",
    "Antifolate resistance": "hsa01523",
    "EGFR tyrosine kinase inhibitor resistance": "hsa01521",
    "Pathways in cancer": "hsa05200",
    "Transcriptional misregulation in cancer": "hsa05202",
    "Chemical carcinogenesis - DNA adducts": "hsa05204",
    "Chemical carcinogenesis - reactive oxygen species": "hsa05208",
    "Chemical carcinogenesis - receptor activation": "hsa05207",
    "Base excision repair": "hsa03410",
    "Nucleotide excision repair": "hsa03420",
    "Mismatch repair": "hsa03430",
    "Homologous recombination": "hsa03440",
    "Non-homologous end-joining": "hsa03450",
    "p53 signaling pathway": "hsa04115",
    "Apoptosis": "hsa04210",
    "Cell cycle": "hsa04110",
    "Oocyte meiosis": "hsa04114",
    "DNA replication": "hsa03030",
    "Pyrimidine metabolism": "hsa00240",
    "Purine metabolism": "hsa00230",
    "One carbon pool by folate": "hsa00670",
    "Folate biosynthesis": "hsa00790",
    "Drug metabolism - cytochrome P450": "hsa00982",
    "Drug metabolism - other enzymes": "hsa00983",
    "Glutathione metabolism": "hsa00480",
    "Autophagy - animal": "hsa04140",
    "MAPK signaling pathway": "hsa04010",
    "NF-kappa B signaling pathway": "hsa04064",
    "HIF-1 signaling pathway": "hsa04066",
    "PI3K-Akt signaling pathway": "hsa04151",
    "TGF-beta signaling pathway": "hsa04350",
    "Rap1 signaling pathway": "hsa04015",
    "TNF signaling pathway": "hsa04668",
    "Ras signaling pathway": "hsa04014",
    "Central carbon metabolism in cancer": "hsa05230",
    "Choline metabolism in cancer": "hsa05231"
}


NATURAL_PRODUCTS_CSV = 'Compound,Chemical_Class,Source_Organism,Kingdom_Domain,Pathway_Category,Primary_Molecular_Targets,KEGG_Pathway_ID,Mechanism_of_Action\nPhloretin,Dihydrochalcone (Flavonoid),Malus domestica (Apple),Plantae,Aerobic Glycolysis & Glucose Transport,"GLUT1, GLUT2 (via HNF6 downregulation)",hsa04931 / hsa00010,"Inhibits glucose transporters GLUT1/2, blocking glucose influx and triggering p53-mediated cell cycle arrest"\nGenistein,Isoflavone,Glycine max (Soybean),Plantae,Aerobic Glycolysis & Glucose Transport,"GLUT1, HK2, HIF-1alpha, Tyrosine kinases",hsa00010 / hsa04066,"Suppresses HIF-1alpha to downregulate GLUT1 and HK2, reducing glucose trapping and metastasis"\nCurcumin,Curcuminoid (Diarylheptanoid),Curcuma longa (Turmeric),Plantae,Aerobic Glycolysis & Lipogenesis,"HK2, ACLY, FASN, NF-kappaB, STAT3",hsa00010 / hsa00061,Detaches HK2 from outer mitochondrial membrane; inhibits ACLY and FASN to block de novo lipogenesis\nEpigallocatechin gallate (EGCG),Flavan-3-ol (Catechin),Camellia sinensis (Green tea),Plantae,Aerobic Glycolysis & Glucose Transport,"HK2, PFK1, DNMTs, VEGFR",hsa00010 / hsa05200,"Disrupts HK2-VDAC mitochondrial binding and inhibits PFK1, impairing glycolytic ATP generation"\nOleanolic Acid,Pentacyclic triterpenoid,Olea europaea (Olive leaves),Plantae,Aerobic Glycolysis & Glucose Transport,"HK2, PFK1, HIF-1alpha, AMPK",hsa00010 / hsa04066,Suppresses glycolytic flux and lactate production via HIF-1alpha downregulation and AMPK activation\nShikonin,Naphthoquinone,Lithospermum erythrorhizon,Plantae,Aerobic Glycolysis & Glucose Transport,PKM2 (Pyruvate kinase M2),hsa00010 / hsa05230,"Selectively inhibits PKM2 catalytic activity without affecting PKM1, starving tumor cells of ATP"\nLapachol,Naphthoquinone,Handroanthus impetiginosus (Lapacho tree),Plantae,Aerobic Glycolysis & Glucose Transport,"PKM2, Mitochondrial ETC",hsa00010 / hsa05230,Inhibits PKM2 and sensitizes cancer cells to mitochondrial uncoupling and ATP depletion\nGossypol,Polyphenolic binaphthyl dialdehyde,Gossypium spp. (Cottonseed),Plantae,Aerobic Glycolysis & Glucose Transport,"LDHA (Lactate dehydrogenase A), Bcl-2/Bcl-xL",hsa00010 / hsa00620,"Competitively inhibits NADH binding to LDHA, blocking lactate production and NAD+ regeneration"\nAstragaloside IV,Cycloartane-type triterpene glycoside,Astragalus membranaceus,Plantae,Aerobic Glycolysis & Glucose Transport,"c-Myc, GLUT1, HK2, LDHA",hsa05230,Downregulates c-Myc-driven transcription of core glycolytic transporters and enzymes\nWogonin,O-methylated flavone,Scutellaria baicalensis (Baikal skullcap),Plantae,Aerobic Glycolysis & Glucose Transport,"HK2, PDHK1, LDHA, p53",hsa00010 / hsa04115,Inhibits glycolysis via p53-dependent suppression of HK2 and PDHK1\nQuercetin,Flavonol,Allium cepa / Capparis spinosa,Plantae,Aerobic Glycolysis & Glucose Transport,"GLUT1, MCT1/4 (Monocarboxylate transporters), PKM2",hsa00010 / hsa05230,"Blocks glucose import and lactate export (MCT1/4), causing intracellular acidification"\nSilibinin (Silybin),Flavonolignan,Silybum marianum (Milk thistle),Plantae,Aerobic Glycolysis & Glucose Transport,"GLUT1, GLUT4, HIF-1alpha, STAT3",hsa04066 / hsa05230,Directly binds and blocks GLUT transporters and suppresses HIF-1alpha translation\nBerberine,Isoquinoline alkaloid,Coptis chinensis / Berberis vulgaris,Plantae,Lipid & Cholesterol Metabolism,"ACLY (ATP citrate lyase), AMPK, Complex I",hsa00020 / hsa04152,"Inhibits Mitochondrial Complex I and ACLY, depleting cytosolic acetyl-CoA and activating AMPK"\nLuteolin,Flavone,Apium graveolens / Petroselinum crispum,Plantae,Lipid & Cholesterol Metabolism,"FASN (Fatty acid synthase), ACC",hsa00061,"Inhibits beta-ketoacyl reductase domain of FASN, halting de novo palmitate synthesis"\n4-Methylumbelliferone,Coumarin,Apiaceae / Realgar-Coptis formulations,Plantae,Lipid & Cholesterol Metabolism,"FASN, HAS2, HAS3",hsa00061 / hsa00520,Dual inhibitor of de novo lipogenesis and UDP-glucuronic acid-dependent hyaluronan synthesis\nResveratrol,Stilbenoid,Vitis vinifera (Grapes),Plantae,Lipid & Cholesterol Metabolism,"SREBP-1c, FASN, SIRT1, AMPK",hsa04152 / hsa00061,Activates SIRT1/AMPK to suppress SREBP-1c proteolytic maturation and fatty acid synthesis\nNaringenin,Flavanone,Citrus spp.,Plantae,Lipid & Cholesterol Metabolism,"ACAT, HMG-CoA reductase, LXRalpha",hsa00100 / hsa04979,"Inhibits cholesterol esterification and promotes cholesterol efflux, disrupting oncogenic lipid rafts"\nCerulenin,Epoxy-carboxamide polyketide,Cephalosporium caerulens (Fungus),Fungi,Lipid & Cholesterol Metabolism,FASN (Beta-ketoacyl-ACP synthase domain),hsa00061,"Irreversibly alkylates the active-site cysteine of FASN, inducing malonyl-CoA accumulation and apoptosis"\nBetulin,Lupane-type triterpenoid,Betula spp. (Birch bark),Plantae,Lipid & Cholesterol Metabolism,SCAP / SREBP-1 & SREBP-2,hsa00061 / hsa00100,"Binds SCAP to retain SREBPs in the ER, blocking both fatty acid and cholesterol biosynthesis"\nLobetyolin,Polyacetylene glycoside,Codonopsis pilosula,Plantae,Amino Acid & Nucleotide Metabolism,ASCT2 (SLC1A5 glutamine transporter),hsa05230 / hsa00250,"Downregulates ASCT2, starving glutamine-addicted tumors of anaplerotic carbon and nitrogen"\nMorin,Flavonol,Maclura pomifera (Osage orange),Plantae,Amino Acid & Nucleotide Metabolism,"beta-catenin, c-Myc, GLS1",hsa05230 / hsa04310,Suppresses Wnt/beta-catenin and c-Myc signaling to co-inhibit glycolysis and glutaminolysis\nEsculetin,Dihydroxycoumarin,Fraxinus spp. (Ash tree),Plantae,Amino Acid & Nucleotide Metabolism,"beta-catenin, c-Myc, GLS1",hsa05230 / hsa04310,Disrupts c-Myc-mediated glutaminolysis and TCA cycle anaplerosis\n"3,3\'-Diindolylmethane (DIM)",Indole alkaloid derivative,Brassica spp. (Cruciferous vegetables),Plantae,Amino Acid & Nucleotide Metabolism,DHODH (Dihydroorotate dehydrogenase),hsa00240,"Inhibits mitochondrial DHODH, halting de novo pyrimidine synthesis and depleting UTP/CTP"\nRabdosianone I,ent-Kaurane diterpenoid,Isodon japonicus,Plantae,Amino Acid & Nucleotide Metabolism,"Thymidylate synthase (TS), ANT2, PHB2",hsa00240 / hsa00670,Promotes proteasomal degradation of thymidylate synthase and impairs mitochondrial ADP/ATP exchange\nHonokiol,Biphenolic lignan,Houpoea officinalis (Magnolia bark),Plantae,Amino Acid & Nucleotide Metabolism,"IDO1 / Tryptophan pathway, PPP, SIRT3",hsa00380 / hsa00030,"Activates mitochondrial SIRT3, suppresses pentose phosphate pathway flux, and blocks kynurenine immunosuppression"\n6-Diazo-5-oxo-L-norleucine (DON),Diazo amino acid analog,Streptomyces spp.,Bacteria,Amino Acid & Nucleotide Metabolism,"Glutaminase (GLS1/2), Amidotransferases",hsa00250 / hsa00230,Glutamine antagonist that irreversibly inhibits glutaminase and glutamine-utilizing purine/pyrimidine enzymes\nAzaserine,Diazoacetyl-L-serine,Streptomyces fragilis,Bacteria,Amino Acid & Nucleotide Metabolism,FGAR amidotransferase (Purine biosynthesis),hsa00230,Competitive glutamine antagonist blocking de novo purine nucleotide biosynthesis\nRhein,Anthraquinone,Rheum palmatum (Rhubarb),Plantae,"Mitochondrial OXPHOS, Redox & Ferroptosis","PDK1/2–PDH axis, Mitochondrial membrane potential",hsa00620 / hsa00190,"Inhibits PDK1/2 to reactivate PDH, forcing oxidative stress and cytochrome c-mediated apoptosis"\nBetulinic Acid,Lupane-type pentacyclic triterpenoid,Betula spp. (White birch bark),Plantae,"Mitochondrial OXPHOS, Redox & Ferroptosis","PDK–PDH axis, Mitochondrial PT pore",hsa00190 / hsa04210,Directly triggers mitochondrial membrane permeabilization and intrinsic apoptosis independent of p53\nGinsenoside Compound K,Dammarane-type triterpene saponin,Panax ginseng (intestinal metabolite),Plantae,"Mitochondrial OXPHOS, Redox & Ferroptosis","Mitochondrial ETC, SOD, Catalase",hsa00190 / hsa04210,Induces mitochondrial ROS burst exceeding endogenous antioxidant capacity\nArtemisinin / Dihydroartemisinin,Sesquiterpene lactone (Endoperoxide),Artemisia annua (Sweet wormwood),Plantae,"Mitochondrial OXPHOS, Redox & Ferroptosis","Intracellular Fe2+, GPX4, System Xc-, Akt/mTOR",hsa04216 / hsa04150,"Iron-dependent cleavage of endoperoxide bridge generates lipid peroxides, triggering ferroptosis"\nGliotoxin,Epipolythiodioxopiperazine (Mycotoxin),Trichoderma spp. / Marine fungi,Fungi,"Mitochondrial OXPHOS, Redox & Ferroptosis","HSP70–AR–MBOAT2 axis, GPX4",hsa04216,"Inhibits GPX4 and phospholipid remodeling, inducing lethal ferroptosis"\nPiperlongumine,Alkaloid amide,Piper longum (Long pepper),Plantae,"Mitochondrial OXPHOS, Redox & Ferroptosis","GSTP1 (Glutathione S-transferase Pi 1), TrxR1",hsa00480,"Depletes intracellular glutathione (GSH) and inhibits TrxR1, selectively elevating ROS in transformed cells"\nParthenolide,Germacranolide sesquiterpene lactone,Tanacetum parthenium (Feverfew),Plantae,"Mitochondrial OXPHOS, Redox & Ferroptosis","GSH depletion, IKKbeta / NF-kappaB, STAT3",hsa00480 / hsa04064,"Michael acceptor moiety covalently modifies thiol groups on GSH and IKKbeta, inducing oxidative apoptosis"\nWithaferin A,Withanolide (Steroidal lactone),Withania somnifera (Ashwagandha),Plantae,"Mitochondrial OXPHOS, Redox & Ferroptosis","KEAP1/Nrf2, GPX4, HSP90, Vimentin",hsa04216 / hsa04141,Inactivates GPX4 and targets KEAP1 to induce non-canonical ferroptosis and proteotoxic stress\nRotenone,Isoflavonoid (Rotenoid),Derris / Lonchocarpus spp.,Plantae,"Mitochondrial OXPHOS, Redox & Ferroptosis",Mitochondrial Complex I (NADH:ubiquinone oxidoreductase),hsa00190,"Blocks electron transfer from iron-sulfur centers in Complex I to ubiquinone, halting OXPHOS ATP"\nOligomycin A,Macrolide,Streptomyces diastatochromogenes,Bacteria,"Mitochondrial OXPHOS, Redox & Ferroptosis",ATP Synthase (Complex V Fo subunit),hsa00190,"Blocks the proton channel of ATP synthase, inhibiting mitochondrial oxidative phosphorylation"\nTanshinone I / IIA,Abietane diterpenoid quinone,Salvia miltiorrhiza (Danshen),Plantae,Master Metabolic Signaling Hubs,"PI3K, Akt, mTORC1, STAT3",hsa04151 / hsa04150,"Inhibits PI3K/Akt/mTORC1 phosphorylation, shutting down anabolic translation and survival signaling"\nHalofuginone,Quinazolinone alkaloid derivative,Dichroa febrifuga,Plantae,Master Metabolic Signaling Hubs,"EPRS (Prolyl-tRNA synthetase), GCN2, Akt/mTORC1",hsa00970 / hsa04150,Inhibits EPRS to trigger GCN2-mediated amino acid starvation response and mTORC1 suppression\nCapsaicin,Capsaicinoid (Vanilloid alkaloid),Capsicum annuum (Chili pepper),Plantae,Master Metabolic Signaling Hubs,"NF-kappaB, STAT3, TRPV1, Complex I/III",hsa04064 / hsa04630,Blocks NF-kappaB/STAT3 transcriptional activation and disrupts mitochondrial electron transport\nSulforaphane,Isothiocyanate,Brassica oleracea (Broccoli sprouts),Plantae,Master Metabolic Signaling Hubs,"HDACs, DNMTs, KEAP1/Nrf2, PKM2",hsa05202 / hsa04141,Inhibits HDACs/DNMTs to reactivate tumor-suppressor genes and modulates Nrf2 antioxidant response\nRapamycin (Sirolimus),Macrolide lactone,Streptomyces hygroscopicus,Bacteria,Master Metabolic Signaling Hubs,FKBP12–mTORC1 complex,hsa04150 / hsa04140,"Allosterically inhibits mTORC1, halting cap-dependent translation, lipogenesis, and inducing autophagy"\nWortmannin,Furanosteroid metabolite,Penicillium funiculosum,Fungi,Master Metabolic Signaling Hubs,PI3K (Phosphoinositide 3-kinase catalytic subunit p110),hsa04151,"Covalent, irreversible inhibitor of PI3K, blocking downstream Akt/mTOR metabolic signaling"\nTrichostatin A (TSA),Hydroxamic acid,Streptomyces hygroscopicus,Bacteria,Master Metabolic Signaling Hubs,Class I & II Histone Deacetylases (HDACs),hsa05202,"Chelates catalytic zinc ion in HDACs, reversing epigenetic silencing of cell-cycle and metabolic regulators"\nRomidepsin (FK228),Bicyclic depsipeptide,Chromobacterium violaceum,Bacteria,Master Metabolic Signaling Hubs,"Class I HDACs (HDAC1, HDAC2)",hsa05202,Prodrug reduced intracellularly to release a zinc-binding thiol that inhibits Class I HDACs\nPaclitaxel (Taxol),Diterpenoid taxane,Taxus brevifolia (Pacific yew),Plantae,Cytoskeletal & Mitotic Dynamics,Beta-tubulin,hsa04110 / hsa04540,"Binds beta-tubulin lumen to hyper-stabilize microtubules, preventing depolymerization and arresting mitosis"\nVinblastine & Vincristine,Bis-indole (Vinca) alkaloids,Catharanthus roseus (Madagascar periwinkle),Plantae,Cytoskeletal & Mitotic Dynamics,Alpha/Beta-tubulin heterodimers,hsa04110 / hsa04540,"Binds vinca domain on tubulin to inhibit microtubule polymerization, collapsing mitotic spindles"\nEribulin Mesylate,Macrocyclic ketone (Halichondrin B analog),Halichondria okadai (Marine sponge),Animalia (Porifera),Cytoskeletal & Mitotic Dynamics,Microtubule plus-ends (Beta-tubulin),hsa04110,"Inhibits microtubule growth phase without affecting shortening, sequestering tubulin into non-productive aggregates"\nColchicine,Tropolone alkaloid,Colchicum autumnale (Autumn crocus),Plantae,Cytoskeletal & Mitotic Dynamics,Beta-tubulin (Colchicine-binding site),hsa04110,"Binds soluble tubulin dimers to induce curved conformation, blocking microtubule assembly"\nEpothilone B (Ixabepilone),16-membered macrolide,Sorangium cellulosum (Myxobacterium),Bacteria,Cytoskeletal & Mitotic Dynamics,Beta-tubulin (Taxane pocket),hsa04110,Stabilizes microtubules similarly to paclitaxel while retaining activity in P-glycoprotein-overexpressing tumors\nCamptothecin,Pentacyclic quinoline alkaloid,Camptotheca acuminata (Happy tree),Plantae,DNA Topology & Replication Stress,DNA Topoisomerase I,hsa03030 / hsa03440,"Stabilizes covalent Topo I-DNA cleavage complexes, causing lethal double-strand breaks during S-phase"\nEtoposide & Teniposide,Podophyllotoxin lignan glycosides,Podophyllum peltatum (Mayapple),Plantae,DNA Topology & Replication Stress,DNA Topoisomerase II,hsa03030 / hsa03440,"Forms ternary complex with Topo II and DNA, preventing religation of cleaved DNA strands"\nDoxorubicin & Daunorubicin,Anthracycline polyketides,Streptomyces peucetius,Bacteria,DNA Topology & Replication Stress,"DNA intercalation, Topoisomerase II, Iron-mediated ROS",hsa03440 / hsa04210,"Intercalates between DNA base pairs, poisons Topo II, and generates cardiotoxic/cytotoxic semiquinone radicals"\nTrabectedin (Yondelis),Tetrahydroisoquinoline alkaloid,Ecteinascidia turbinata (Marine tunicate),Animalia (Chordata),DNA Topology & Replication Stress,"DNA minor groove (N2 of guanine), TC-NER machinery",hsa03420,"Alkylates guanine N2 in the DNA minor groove, trapping transcription-coupled nucleotide excision repair complexes"\nBleomycin,Glycopeptide antibiotic,Streptomyces verticillus,Bacteria,DNA Topology & Replication Stress,DNA (Fe2+/O2-dependent strand scission),hsa03450 / hsa04115,Chelates Fe(II) and reduces molecular oxygen to cleave DNA phosphodiester bonds\nMitomycin C,Mitomycin quinone,Streptomyces caespitosus,Bacteria,DNA Topology & Replication Stress,DNA (GpC inter-strand cross-linking),hsa03460,Bioreductively activated under hypoxia to form covalent inter-strand DNA cross-links\nActinomycin D (Dactinomycin),Chromopeptide lactone,Streptomyces parvulus,Bacteria,DNA Topology & Replication Stress,"DNA (GC-rich transcription initiation complexes), RNA Polymerase",hsa03020,"Intercalates into GC-rich DNA duplexes, blocking RNA polymerase elongation"\nSalinosporamide A (Marizomib),Beta-lactone-gamma-lactam,Salinispora tropica (Marine actinomycete),Bacteria,Proteostasis & Translation,"20S Proteasome (beta1, beta2, beta5 catalytic subunits)",hsa03050,Irreversibly acylates the N-terminal threonine of all three 20S proteasome proteolytic subunits\nHomoharringtonine (Omacetaxine),Cephalotaxine alkaloid ester,Cephalotaxus harringtonia (Plum yew),Plantae,Proteostasis & Translation,80S Ribosome (A-site cleft),hsa03010,"Inhibits initial elongation step of protein synthesis, rapidly depleting short-lived oncoproteins (Mcl-1, c-Myc)"\nPlitidepsin (Aplidine),Cyclic depsipeptide,Aplidium albicans (Marine tunicate),Animalia (Chordata),Proteostasis & Translation,eEF1A2 (Eukaryotic translation elongation factor 1A2),hsa03013 / hsa04010,"Targets eEF1A2 to disrupt protein folding/transport, activating Rac1/JNK oxidative apoptosis"\nGeldanamycin / Herbimycin A,Benzoquinone ansamycin,Streptomyces hygroscopicus,Bacteria,Proteostasis & Translation,HSP90 (N-terminal ATP-binding pocket),hsa04141,"Inhibits HSP90 chaperone ATPase activity, triggering ubiquitin-proteasomal degradation of client oncoproteins"\nCelastrol,Quinone methide triterpenoid,Tripterygium wilfordii (Thunder god vine),Plantae,Proteostasis & Translation,"HSP90-Cdc37 complex, 26S Proteasome, NF-kappaB",hsa04141 / hsa03050,Disrupts HSP90-Cdc37 protein-protein interaction and inhibits chymotrypsin-like proteasome activity\nBafilomycin A1,Plecomacrolide,Streptomyces griseus,Bacteria,Proteostasis & Translation,Vacuolar-type H+-ATPase (V-ATPase),hsa04140 / hsa04142,"Inhibits V-ATPase, preventing lysosomal acidification and autophagosome-lysosome fusion"\n'

@st.cache_data
def load_natural_products():
    from io import StringIO
    return pd.read_csv(StringIO(NATURAL_PRODUCTS_CSV)).fillna("")

def parse_human_gene_catalog(raw):
    """KEGG organism lists have ID, gene type, position, and description columns.
    Legacy two-column lists are accepted. Only parse the final description column.
    """
    import re
    lookup = {}
    primary = {}
    if not isinstance(raw, str):
        raise ValueError("Human gene catalog unavailable")
    for line in raw.splitlines():
        fields = line.split("\t")
        if len(fields) not in (2, 4) or not re.fullmatch(r"hsa:\d+", fields[0]):
            continue
        description = fields[-1]
        if ";" not in description:
            continue
        names = [v.strip() for v in description.split(";", 1)[0].split(",")]
        if not names or not re.fullmatch(r"[A-Za-z0-9_.-]+", names[0]):
            continue
        primary.setdefault(names[0].casefold(), set()).add(names[0])
        for name in names:
            if re.fullmatch(r"[A-Za-z0-9_.-]+", name):
                lookup.setdefault(name.casefold(), set()).add(names[0])
    lookup.update(primary)
    if not lookup:
        raise ValueError("No valid human gene symbols parsed; comparison disabled")
    return lookup

@st.cache_data(ttl=86400)
def human_gene_lookup():
    return parse_human_gene_catalog(KEGG().list("hsa"))

TARGET_ALIASES = {
    "glut1": "SLC2A1", "glut2": "SLC2A2", "glut4": "SLC2A4",
    "hif-1alpha": "HIF1A", "c-myc": "MYC", "p53": "TP53",
    "beta-catenin": "CTNNB1", "asct2": "SLC1A5", "trxr1": "TXNRD1",
    "srebp-1c": "SREBF1", "lxralpha": "NR1H3", "gls1": "GLS",
    "thymidylate synthase": "TYMS", "dna topoisomerase i": "TOP1",
    "vimentin": "VIM", "eef1a2": "EEF1A2", "gcn2": "EIF2AK4",
}

def resolve_targets(text, lookup):
    import re
    rows = []
    tokens = re.split(r",(?![^()]*\))", text)
    for token in tokens:
        token = token.strip()
        name = re.sub(r"\s*\([^)]*\)", "", token).strip()
        candidate = TARGET_ALIASES.get(name.casefold(), name)
        ambiguous = {"nf-kappab", "nf-kb", "nf-κb", "ampk", "akt", "pi3k",
                     "hsp90", "hsp70", "pfk1", "dnmts", "vegfr", "acc", "acat",
                     "sod", "hdacs", "beta-tubulin", "dna topoisomerase ii"}
        matches = set() if name.casefold() in ambiguous else lookup.get(candidate.casefold(), set())
        symbol = next(iter(matches)) if len(matches) == 1 else ""
        rows.append({"Reported target": token, "Gene": symbol,
                     "Mapping status": "Gene name matched (not evidence of compound activity)" if symbol
                     else "Unresolved: manual review required"})
    return rows

CURCUMIN_EVIDENCE = {
    "HK2": {"Evidence status": "Supported: cancer cell study", "Cancer/model": "HCT116 and HT29 colorectal cancer cells",
        "Finding": "Reduced HKII expression/activity and mitochondrial dissociation reported",
        "Reference": "https://pubmed.ncbi.nlm.nih.gov/25229889/", "DOI": "10.1097/CAD.0000000000000132",
        "Review scope": "Primary research abstract checked; full-text/quality audit pending", "Eligible": True},
    "FASN": {"Evidence status": "Supported: cancer cell study", "Cancer/model": "MDA-MB-231 breast cancer cells",
        "Finding": "Reduced FAS activity, expression and mRNA; apoptosis reported",
        "Reference": "https://pubmed.ncbi.nlm.nih.gov/26985864/", "DOI": "10.3892/or.2016.4682",
        "Review scope": "Primary research abstract checked; full-text/quality audit pending", "Eligible": True},
    "STAT3": {"Evidence status": "Supported: cancer cell study", "Cancer/model": "Hodgkin lymphoma cell models",
        "Finding": "Suppression of STAT3 activation reported; direct binding not established here",
        "Reference": "https://pubmed.ncbi.nlm.nih.gov/18386790/", "DOI": "10.1002/ijc.23477",
        "Review scope": "Primary research abstract checked; full-text/quality audit pending", "Eligible": True},
    "NF-kappaB": {"Evidence status": "Supported signaling effect; gene identity unresolved", "Cancer/model": "Hodgkin lymphoma cell models",
        "Finding": "Suppression of NF-kappaB activation reported; family/complex not assigned to one gene",
        "Reference": "https://pubmed.ncbi.nlm.nih.gov/18386790/", "DOI": "10.1002/ijc.23477",
        "Review scope": "Primary research abstract checked; full-text/quality audit pending", "Eligible": False},
    "ACLY": {"Evidence status": "Context mismatch: cancer-specific claim not established by checked source",
        "Cancer/model": "NAFLD models; primary mouse hepatocytes, mice, HepG2/HEK293T and recombinant ACLY",
        "Finding": "Citrate metabolism/lipid effects studied for fatty liver disease; not validation of an anticancer ACLY mechanism",
        "Reference": "https://doi.org/10.1021/acs.jafc.1c03105", "DOI": "10.1021/acs.jafc.1c03105",
        "Review scope": "Primary publisher abstract checked; full-text/quality audit pending", "Eligible": False},
}

def annotate_evidence(compound, rows):
    for row in rows:
        evidence = CURCUMIN_EVIDENCE.get(row["Reported target"]) if compound == "Curcumin" else None
        row.update(evidence or {"Evidence status": "Pending: association not yet reviewed", "Cancer/model": "",
            "Finding": "Supplied dataset claim only", "Reference": "", "DOI": "",
            "Review scope": "Not reviewed", "Eligible": False})
    return rows

natural_df = load_natural_products()
natural_records = natural_df.set_index("Compound").to_dict("index")
NATURAL_PRODUCT_PATHWAYS = {
    name: row["KEGG_Pathway_ID"] for name, row in natural_records.items()
}


cancer_options = {
    name: pid
    for name, pid in all_paths.items()
    if any(
        keyword in name.lower()
        for keyword in CANCER_KEYWORDS
    )
}


chemo_options = CHEMOTHERAPY_PATHWAYS


natural_options = NATURAL_PRODUCT_PATHWAYS


st.sidebar.markdown("---")

st.sidebar.subheader("Load Examples")


PATHWAY_MODE = "Pathway level: genes in the compound's KEGG pathways"
TARGET_MODE = "Target level: reported molecular targets only"

EXAMPLES = {
    "simple": {
        "cancer": ["Melanoma", "Colorectal cancer"],
        "chemo": ["Platinum drug resistance"],
        "natural": ["Curcumin"],
        "about": "Two cancers, one drug-resistance pathway and one natural product (Curcumin). "
                 "Shows which genes from Curcumin's KEGG pathways (glycolysis, fatty acid "
                 "biosynthesis) also appear in each cancer pathway.",
    },
    "complex": {
        "cancer": ["Melanoma", "Renal cell carcinoma", "Gastric cancer", "Colorectal cancer"],
        "chemo": ["Platinum drug resistance", "p53 signaling pathway"],
        "natural": ["Curcumin", "Shikonin", "Paclitaxel (Taxol)", "Camptothecin",
                    "Rapamycin (Sirolimus)"],
        "about": "Four cancers, two pharmaceutical pathways and five natural products from "
                 "different mechanism groups (metabolism, cytoskeleton, DNA damage, mTOR "
                 "signaling). Compare which cancers each compound's pathways reach.",
    },
}


def set_example_state(simple=True):
    ex = EXAMPLES["simple" if simple else "complex"]
    st.session_state.cancer_key = [k for k in ex["cancer"] if k in cancer_options]
    st.session_state.chemo_key = [k for k in ex["chemo"] if k in chemo_options]
    st.session_state.natural_key = [k for k in ex["natural"] if k in natural_options]
    st.session_state.np_mode = PATHWAY_MODE
    st.session_state.example_about = ex["about"]


if "cancer_key" not in st.session_state:

    st.session_state.cancer_key = [
        k
        for k in cancer_options.keys()
        if k in [
            "Melanoma",
            "Renal cell carcinoma"
        ]
    ]


if "chemo_key" not in st.session_state:

    st.session_state.chemo_key = []


if "natural_key" not in st.session_state:

    st.session_state.natural_key = []


st.sidebar.button(
    "Load Simple Example",
    on_click=set_example_state,
    args=(True,)
)


st.sidebar.button(
    "Load Complex Example",
    on_click=set_example_state,
    args=(False,)
)

if st.session_state.get("example_about"):
    st.sidebar.caption("Loaded example: " + st.session_state.example_about)


st.sidebar.markdown("---")


st.sidebar.subheader("Cancer Pathways")

sel_cancer = st.sidebar.multiselect(
    "Select cancer pathways:",
    list(cancer_options.keys()),
    format_func=lambda name: (
        f"{name} ({cancer_options[name]})"
    ),
    key="cancer_key"
)


st.sidebar.subheader("Therapeutic Pathways")

sel_chemo = st.sidebar.multiselect(
    "Select pharmaceutical pathways:",
    list(chemo_options.keys()),
    format_func=lambda name: (
        f"{name} ({chemo_options[name]})"
    ),
    key="chemo_key"
)


sel_natural = st.sidebar.multiselect(
    "Select natural compounds:",
    list(natural_options.keys()),
    format_func=lambda name: (
        f"{name} ({natural_options[name]})"
    ),
    key="natural_key"
)


combined_options = {
    **cancer_options,
    **chemo_options,
    **natural_options
}


selected_pathways = (
    list(dict.fromkeys(sel_cancer + sel_chemo + sel_natural))
)


target_tables = {}
np_mode = st.sidebar.radio("Natural product analysis", [PATHWAY_MODE, TARGET_MODE], key="np_mode",
    help="Pathway level uses the KEGG pathway IDs listed for each compound in the dataset "
         "(what Dr. Crasto's sheet provides). Target level uses only the named targets, "
         "which is narrower but closer to the compound's direct action.")
compound_pathway_ids = {c: re.findall(r"hsa\d{5}", natural_records[c]["KEGG_Pathway_ID"])
                        for c in natural_records}
compounds_by_pid = {}
for _c, _pids in compound_pathway_ids.items():
    for _p in _pids:
        compounds_by_pid.setdefault(_p, []).append(_c)


def join_names(names, limit=3):
    names = list(names)
    if not names:
        return ""
    if len(names) > limit:
        return ", ".join(names[:limit]) + f" and {len(names) - limit} more"
    if len(names) == 1:
        return names[0]
    return ", ".join(names[:-1]) + " and " + names[-1]

include_pending = np_mode == TARGET_MODE and st.sidebar.checkbox("Include mapped associations awaiting cancer-evidence review", value=False,
    help="Default comparisons use only currently reviewed cancer-cell associations. This is not clinical validation.")
pid_to_name = {pid: name for name, pid in all_paths.items()}
with st.expander(f"All {len(natural_records)} natural products: KEGG pathway overview", expanded=False):
    rows = [{"Compound": c, "Pathway category": natural_records[c]["Pathway_Category"],
             "KEGG pathway": pid, "Pathway name": pid_to_name.get(pid, "Not found in KEGG human list")}
            for c, pids in compound_pathway_ids.items() for pid in pids]
    overview_df = pd.DataFrame(rows)
    freq_df = (overview_df.groupby(["KEGG pathway", "Pathway name"])["Compound"]
               .agg(Compounds=lambda x: ", ".join(sorted(x)), Count="count")
               .reset_index().sort_values("Count", ascending=False))
    st.write(f"{freq_df.shape[0]} distinct KEGG pathways across {len(natural_records)} compounds, "
             "ranked by how many compounds list them.")
    st.dataframe(freq_df, width="stretch", hide_index=True)
    st.download_button("Download pathway frequency table", freq_df.to_csv(index=False).encode(),
                       "natural_product_pathway_frequency.csv", "text/csv")
    st.download_button("Download compound-to-pathway list", overview_df.to_csv(index=False).encode(),
                       "natural_product_pathways.csv", "text/csv")

if sel_natural:
    st.header("Natural compound details")
    st.caption("Reported associations from the supplied dataset, with a limited Curcumin evidence audit. "
               "Direct binding and clinical effectiveness are not established by these comparisons. Pathway membership is not a compound target claim.")
    try:
        lookup = human_gene_lookup()
    except Exception as exc:
        lookup = {}
        st.error(f"Cannot load the human gene catalog: {exc}. Target comparisons are unavailable; retry later.")
    for compound in sel_natural:
        record = natural_records[compound]
        target_tables[compound] = annotate_evidence(compound, resolve_targets(record["Primary_Molecular_Targets"], lookup))
        with st.expander(compound, expanded=True):
            st.write("Source:", record["Source_Organism"])
            st.write("Chemical class:", record["Chemical_Class"])
            st.write("Original supplied mechanism (not fully verified):", record["Mechanism_of_Action"])
            if compound == "Curcumin":
                st.info("Evidence audit: HK2, FASN and STAT3 effects are supported by cancer-cell studies. "
                        "NF-kappaB is retained as a signaling effect, not one gene. "
                        "The checked ACLY study concerns fatty liver disease; the anticancer ACLY claim remains unestablished. "
                        "These studies do not establish oral treatment effectiveness or melanoma-specific activity.")
            st.write("Reported pathway category:", record["Pathway_Category"])
            for pid in re.findall(r"hsa\d{5}", record["KEGG_Pathway_ID"]):
                others = [c for c in compounds_by_pid.get(pid, []) if c != compound]
                st.markdown(f"Associated pathway: [{pid}](https://www.kegg.jp/pathway/{pid}) "
                            f"{pid_to_name.get(pid, '')}"
                            + (f" — also listed in the spreadsheet for: {', '.join(others)}" if others
                               else " — no other natural product in the spreadsheet lists this pathway"))
            display_targets = pd.DataFrame(target_tables[compound]).drop(columns=["Eligible"])
            st.dataframe(display_targets, width="stretch")
            for evidence in target_tables[compound]:
                if evidence["Reference"]:
                    st.markdown(f"{evidence['Reported target']}: [supporting source]({evidence['Reference']}) — {evidence['Evidence status']}")
            st.caption("Evidence audit currently covers Curcumin only. Other entries remain pending. Gene-name matching and biological evidence are separate checks.")
    details = natural_df[natural_df["Compound"].isin(sel_natural)].copy()
    details["Verification_Status"] = details["Compound"].map(lambda c: "Partial primary-abstract audit; see target evidence export" if c == "Curcumin" else "Unreviewed supplied associations")
    st.download_button("Download selected compound details", details.to_csv(index=False).encode(),
                       "selected_compound_details.csv", "text/csv")
    with st.expander("Starting bibliography (not row-level verification)"):
        for label, doi in [
            ("Mangal et al., NPACT (2013 issue; online 2012)", "10.1093/nar/gks1047"),
            ("Chunarkar-Patil et al. (2024)", "10.3390/biomedicines12010201"),
            ("Koehn and Carter (2005)", "10.1038/nrd1657"),
            ("Newman and Cragg (2012)", "10.1021/np200906s"),
            ("Papadopoulou et al. (2026), corrected DOI", "10.3390/ph19060910"),
        ]:
            st.markdown(f"[{label}](https://doi.org/{doi})")

if selected_pathways:


    p2g = {}

    with st.spinner(
        f"Fetching {len(selected_pathways)} pathways..."
    ):

        with concurrent.futures.ThreadPoolExecutor() as executor:

            future_to_pathway = {

                executor.submit(
                    get_genes_from_pathway,
                    combined_options[pathway]
                ): pathway

                for pathway in dict.fromkeys(sel_cancer + sel_chemo)
            }
            compound_pids = list(dict.fromkeys(
                pid for c in sel_natural for pid in compound_pathway_ids[c]))
            pid_futures = {executor.submit(get_genes_from_pathway, pid): pid
                           for pid in compound_pids}

            for future in concurrent.futures.as_completed(
                future_to_pathway
            ):

                pathway = future_to_pathway[future]

                try:
                    p2g[pathway] = future.result()
                except Exception as exc:
                    st.error(f"Pathway data unavailable: {exc}. Comparison stopped to avoid misleading zero overlaps.")
                    st.stop()

            pid_genes = {}
            for future in concurrent.futures.as_completed(pid_futures):
                try:
                    pid_genes[pid_futures[future]] = future.result()
                except Exception as exc:
                    st.error(f"Compound pathway data unavailable: {exc}.")
                    st.stop()


    for compound in sel_natural:
        if np_mode == PATHWAY_MODE:
            p2g[compound] = set().union(*(pid_genes.get(pid, set())
                                          for pid in compound_pathway_ids[compound]))
        else:
            p2g[compound] = {row["Gene"] for row in target_tables[compound]
                             if row["Gene"] and (include_pending or row["Eligible"])}
        if not p2g[compound] and np_mode == TARGET_MODE:
            st.warning(f"{compound}: no eligible resolved targets under the current evidence filter. "
                       "An empty comparison does not establish absence of biological overlap.")

    if sel_natural:
        st.header("Natural products: pathways and cancers")
        st.caption("Each row is one KEGG pathway listed for a compound in the supplied spreadsheet. "
                   "'Selected cancer pathways sharing genes' lists the cancer pathways you selected that "
                   "contain at least one gene from that pathway. Shared genes indicate a possible link, "
                   "not a demonstrated effect of the compound on that cancer.")
        map_rows = []
        for compound in sel_natural:
            for pid in compound_pathway_ids[compound]:
                genes = pid_genes.get(pid, set())
                hits = {c: len(genes & p2g.get(c, set())) for c in sel_cancer}
                hits = {c: n for c, n in hits.items() if n}
                map_rows.append({
                    "Natural product": compound,
                    "Mechanism group": natural_records[compound]["Pathway_Category"],
                    "KEGG pathway": pid,
                    "Pathway name": pid_to_name.get(pid, "Not in KEGG human pathway list"),
                    "Genes in pathway": len(genes),
                    "All natural products listing this pathway (spreadsheet)": ", ".join(compounds_by_pid.get(pid, [])),
                    "Selected cancer pathways sharing genes": "; ".join(
                        f"{c} ({n} gene{'s' if n != 1 else ''})" for c, n in sorted(hits.items(), key=lambda x: -x[1])) or "None",
                })
        map_df = pd.DataFrame(map_rows)
        st.dataframe(map_df, width="stretch", hide_index=True)
        st.download_button("Download natural product pathway map", map_df.to_csv(index=False).encode(),
                           "natural_product_pathway_cancer_map.csv", "text/csv")

    if sel_natural:
        st.header("Compound pathway genes shared with cancer pathways" if np_mode == PATHWAY_MODE
                  else "Compound targets shared with cancer pathways")
        try:
            universe = gene_universe_size()
        except Exception:
            universe = None
        comparison = []
        for compound in sel_natural:
            for cancer in sel_cancer:
                shared = sorted(p2g[compound] & p2g.get(cancer, set()))
                stats = overlap_stats(p2g[compound], p2g.get(cancer, set()), universe) if universe else {}
                comparison.append({"Compound": compound, "Cancer pathway": cancer,
                    "Compound genes": len(p2g[compound]),
                    "Cancer pathway genes": len(p2g.get(cancer, set())),
                    "Shared gene count": len(shared),
                    "Expected by chance": round(stats["expected"], 2) if stats else None,
                    "Fold enrichment": round(stats["fold"], 2) if stats else None,
                    "p-value": stats.get("p"),
                    "Cosine similarity": round(stats["cosine"], 3) if stats else None,
                    "Shared genes": ", ".join(shared),
                    "Status": ("Genes from the compound's listed KEGG pathways (pathway-level, not direct targets)"
                               if np_mode == PATHWAY_MODE
                               else "No eligible targets; overlap unavailable" if not p2g[compound]
                               else "Descriptive overlap; pending associations included" if include_pending
                               else "Descriptive overlap of reviewed cell-study associations; cancer contexts may differ")})
        if comparison:
            comparison_df = pd.DataFrame(comparison)
            if universe:
                comparison_df.insert(comparison_df.columns.get_loc("p-value") + 1, "Adjusted p (FDR)",
                                     bh_adjust(comparison_df["p-value"]))
                comparison_df.insert(comparison_df.columns.get_loc("Adjusted p (FDR)") + 1,
                                     "Significant (FDR < 0.05)", comparison_df["Adjusted p (FDR)"] < 0.05)
                st.caption(f"Hypergeometric test against {universe:,} KEGG-annotated human genes, with "
                           "Benjamini\u2013Hochberg correction across the rows of this table. Fold "
                           "enrichment = shared genes / genes expected by chance. Cosine similarity = "
                           "shared / \u221a(compound genes \u00d7 cancer genes).")
            else:
                st.caption("Statistics unavailable: the KEGG gene list could not be loaded.")
            st.dataframe(comparison_df, width="stretch", column_config={
                "p-value": st.column_config.NumberColumn(format="%.2e"),
                "Adjusted p (FDR)": st.column_config.NumberColumn(format="%.2e")})
            st.download_button("Download compound–cancer overlaps", comparison_df.to_csv(index=False).encode(),
                               "compound_cancer_overlaps.csv", "text/csv")
        else:
            st.info("Select a cancer pathway to compare with the reported compound targets.")
        mapping_df = pd.DataFrame([{"Compound": c, **row} for c in sel_natural for row in target_tables[c]])
        st.download_button("Download target mapping and unresolved names", mapping_df.to_csv(index=False).encode(),
                           "compound_target_mapping.csv", "text/csv")


    flat_genes = [
        gene
        for genes in p2g.values()
        for gene in genes
    ]

    gene_counts = Counter(flat_genes)


    g2c = {}

    for gene in gene_counts:

        g2c[gene] = set()

        for cancer_name in sel_cancer:

            if gene in p2g.get(cancer_name, set()):

                g2c[gene].add(cancer_name)


    st.header("Pathway-gene network: " + (join_names(selected_pathways, 4)))

    st.info(
        "The network combines KEGG pathway membership with unverified reported compound target associations. "
        "Green squares are compounds, not pathways. "
        "Node position is determined by the network layout and should "
        "not be interpreted as a quantitative measure of biological similarity."
    )


    G = nx.Graph()


    for pathway in p2g:

        if pathway in sel_cancer:

            pathway_type = "cancer"

        elif pathway in sel_natural:

            pathway_type = "natural"

        elif pathway in sel_chemo:

            pathway_type = "pharmaceutical"

        else:

            pathway_type = "pathway"


        G.add_node(
            pathway,
            type=pathway_type
        )


    for gene, count in gene_counts.items():

        G.add_node(
            gene,
            type="gene",
            count=count
        )


    for pathway, genes in p2g.items():

        for gene in genes:

            G.add_edge(
                pathway,
                gene
            )


    pos = nx.spring_layout(
        G,
        k=0.5,
        seed=42
    )


    edge_x = []
    edge_y = []


    for u, v in G.edges():

        x0, y0 = pos[u]
        x1, y1 = pos[v]

        edge_x.extend([
            x0,
            x1,
            None
        ])

        edge_y.extend([
            y0,
            y1,
            None
        ])


    edge_trace = go.Scatter(
        x=edge_x,
        y=edge_y,
        mode="lines",
        line=dict(
            color="#888",
            width=0.6
        ),
        hoverinfo="none",
        showlegend=False
    )


    cancer_colors = [

        "#D62728",
        "#1F77B4",
        "#2CA02C",
        "#9467BD",
        "#FF7F0E",
        "#17BECF",
        "#8C564B",
        "#E377C2"
    ]


    cancer_color_map = {

        cancer_name:
            cancer_colors[index % len(cancer_colors)]

        for index, cancer_name
        in enumerate(sel_cancer)
    }


    pathway_traces = []


    for pathway in p2g:

        node_type = G.nodes[pathway]["type"]

        x = pos[pathway][0]
        y = pos[pathway][1]


        if node_type == "cancer":

            node_color = cancer_color_map[pathway]
            node_symbol = "circle"

        elif node_type == "natural":

            node_color = "#228B22"
            node_symbol = "square"

        elif node_type == "pharmaceutical":

            node_color = "#0000CD"
            node_symbol = "square"

        else:

            node_color = "gray"
            node_symbol = "circle"


        pathway_trace = go.Scatter(

            x=[x],
            y=[y],

            mode="markers+text",

            text=[pathway],

            textposition="top center",

            marker=dict(

                size=18,

                color=node_color,

                symbol=node_symbol,

                line=dict(
                    width=1.5,
                    color="black"
                )
            ),

            hovertemplate=(
                "<b>%{text}</b>"
                "<br>Listed pathway association: "
                + (", ".join(f"{pid} {pid_to_name.get(pid, '')}".strip()
                             for pid in compound_pathway_ids[pathway])
                   if node_type == "natural" else combined_options[pathway])
                + (f"<br>Genes linked here: {len(p2g.get(pathway, set()))}")
                + ("<br>Natural products listing this pathway: "
                   + join_names(compounds_by_pid[combined_options[pathway]], 6)
                   if node_type != "natural" and combined_options[pathway] in compounds_by_pid else "")
                + "<br>Node type: "
                + node_type.capitalize()
                + "<extra></extra>"
            ),

            showlegend=False
        )


        pathway_traces.append(
            pathway_trace
        )


    gene_x = []
    gene_y = []

    gene_text = []
    gene_color = []


    total_selected_cancers = len(
        sel_cancer
    )


    unique_other = Counter()

    for gene in gene_counts:

        x = pos[gene][0]
        y = pos[gene][1]

        gene_x.append(x)
        gene_y.append(y)


        cancers_for_gene = g2c.get(
            gene,
            set()
        )

        num_cancers = len(
            cancers_for_gene
        )


        other_nodes = [n for n in p2g if n not in sel_cancer and gene in p2g[n]]
        compound_nodes = [n for n in other_nodes if n in sel_natural]

        if total_selected_cancers > 1 and num_cancers == total_selected_cancers:
            color = "hotpink"
            category = ("Present in all selected cancer pathways: "
                        + join_names(sel_cancer, 6))
        elif 1 < num_cancers < total_selected_cancers:
            color = "cyan"
            category = "Present in " + join_names(sorted(cancers_for_gene), 6)
        elif num_cancers == 1:
            cancer_name = next(iter(cancers_for_gene))
            color = cancer_color_map[cancer_name]
            category = "Unique to " + cancer_name + " (among the selected cancers)"
        else:
            color = "lightgray"
            if len(other_nodes) == 1:
                category = "Unique to " + other_nodes[0]
            else:
                category = "Only in " + join_names(other_nodes, 6)
            if sel_cancer:
                category += "; not in " + join_names(sel_cancer, 6)

        if cancers_for_gene and compound_nodes:
            color = "gold"
            category += ("; also linked to " + join_names(compound_nodes, 6)
                         + (" (via KEGG pathways)" if np_mode == PATHWAY_MODE
                            else " (reported target, association unverified)"))
        if not cancers_for_gene and len(other_nodes) == 1:
            unique_other[other_nodes[0]] += 1
        if other_nodes and (cancers_for_gene or len(other_nodes) > 1):
            category += "<br>Connected to: " + join_names(sorted(set(other_nodes) | cancers_for_gene), 8)
        gene_color.append(color)


        gene_text.append(
            f"{gene}<br>{category}"
        )


    gene_trace = go.Scatter(

        x=gene_x,
        y=gene_y,

        mode="markers",

        marker=dict(

            size=10,

            color=gene_color,

            line=dict(
                width=1,
                color="black"
            )
        ),

        text=gene_text,

        hoverinfo="text",

        showlegend=False
    )


    fig = go.Figure()


    fig.add_trace(
        edge_trace
    )


    for trace in pathway_traces:

        fig.add_trace(
            trace
        )


    fig.add_trace(
        gene_trace
    )


    left = join_names(sel_cancer) or "No cancer pathway"
    right = join_names(list(sel_natural) + list(sel_chemo))
    network_title = f"{left} vs. {right}: shared genes" if right else f"{left}: pathway genes"

    def legend_entry(name, color, symbol="circle", size=10, group="Genes"):
        fig.add_trace(go.Scatter(
            x=[None], y=[None], mode="markers", name=name,
            marker=dict(size=size, color=color, symbol=symbol, line=dict(width=1, color="black")),
            legendgroup=group, legendgrouptitle_text=group, hoverinfo="skip"))

    for cancer_name, c in cancer_color_map.items():
        legend_entry(f"{cancer_name} (cancer pathway)", c, size=14, group="Pathway nodes")
    if sel_natural:
        legend_entry("Natural compound", "#228B22", "square", 14, "Pathway nodes")
    if sel_chemo:
        legend_entry("Pharmaceutical pathway", "#0000CD", "square", 14, "Pathway nodes")

    non_cancer = [n for n in p2g if n not in sel_cancer]
    if sel_natural:
        legend_entry(f"{join_names(sel_natural, 2)} genes also in "
                     + (join_names(sel_cancer, 2) if sel_cancer else "a cancer"), "gold")
    if total_selected_cancers > 1:
        legend_entry("In all: " + join_names(sel_cancer, 2), "hotpink")
    if total_selected_cancers > 2:
        legend_entry("In several (not all) selected cancers", "cyan")
    for cancer_name, c in cancer_color_map.items():
        legend_entry(f"Unique to {cancer_name}", c)
    if len(non_cancer) == 1:
        legend_entry(f"Unique to {non_cancer[0]}", "lightgray")
    elif non_cancer:
        legend_entry("Not in " + (join_names(sel_cancer, 2) if sel_cancer else "any cancer")
                     + " (only in " + join_names(non_cancer, 2) + ")", "lightgray")

    fig.update_layout(
        showlegend=True,
        legend=dict(x=1.01, y=1, xanchor="left", yanchor="top",
                    bgcolor="rgba(255,255,255,0.9)", bordercolor="#ccc", borderwidth=1,
                    font=dict(size=12), groupclick="toggleitem"),

        title=network_title,

        xaxis=dict(
            showgrid=False,
            zeroline=False,
            showticklabels=False
        ),

        yaxis=dict(
            showgrid=False,
            zeroline=False,
            showticklabels=False
        ),

        margin=dict(
            b=20,
            l=5,
            r=260,
            t=60
        ),

        hovermode="closest",

        plot_bgcolor="white",

        height=750
    )


    st.plotly_chart(
        fig,
        width="stretch"
    )


    st.markdown("---")


    st.subheader("Legend for this search")


    color_counts = Counter(gene_color)

    def swatch(color, square=False):
        shape = "&#9632;" if square else "&#9679;"
        return f'<span style="color:{color}; font-size:1.3em;">{shape}</span>'

    lines = ["**Pathway nodes**"]
    for cancer_name, c in cancer_color_map.items():
        lines.append(f"- {swatch(c)} **{cancer_name}** (cancer pathway, {cancer_options[cancer_name]}): "
                     f"{len(p2g.get(cancer_name, set()))} genes")
    for compound in sel_natural:
        pw = ", ".join(f"{pid_to_name.get(p, p)} ({p})" for p in compound_pathway_ids[compound])
        lines.append(f"- {swatch('#228B22', True)} **{compound}** (natural product): "
                     f"{len(p2g.get(compound, set()))} genes"
                     + (f" from {pw}" if np_mode == PATHWAY_MODE else " from its matched reported targets"))
    for chemo in sel_chemo:
        np_list = compounds_by_pid.get(chemo_options[chemo], [])
        lines.append(f"- {swatch('#0000CD', True)} **{chemo}** (pharmaceutical pathway, {chemo_options[chemo]}): "
                     f"{len(p2g.get(chemo, set()))} genes"
                     + (f"; listed in the spreadsheet for {join_names(np_list, 5)}" if np_list else ""))

    lines.append("")
    lines.append("**Gene nodes in this search**")
    if sel_natural and color_counts["gold"]:
        lines.append(f"- {swatch('gold')} **{color_counts['gold']} genes** linked to "
                     f"{join_names(sel_natural, 5)} that also appear in "
                     f"{join_names(sel_cancer, 5) or 'a selected cancer pathway'} "
                     "(gold takes priority over the cancer colors below)")
    if total_selected_cancers > 1:
        lines.append(f"- {swatch('hotpink')} **{color_counts['hotpink']} genes** in all of "
                     f"{join_names(sel_cancer, 6)}")
    if total_selected_cancers > 2:
        lines.append(f"- {swatch('cyan')} **{color_counts['cyan']} genes** in more than one, but not all, "
                     "of the selected cancers")
    for cancer_name, c in cancer_color_map.items():
        lines.append(f"- {swatch(c)} **{color_counts[c]} genes** unique to {cancer_name}")
    for node, n in unique_other.items():
        lines.append(f"- {swatch('lightgray')} **{n} genes** unique to {node}")
    shared_gray = color_counts["lightgray"] - sum(unique_other.values())
    if shared_gray > 0:
        lines.append(f"- {swatch('lightgray')} **{shared_gray} genes** shared only among "
                     f"{join_names([n for n in p2g if n not in sel_cancer], 5)} (not in any selected cancer)")
    lines.append("")
    lines.append("Lines connect each gene to the pathways or natural products it belongs to. "
                 "Hover over a gene to see exactly which ones. Shared genes suggest possible links, "
                 "not demonstrated effects.")
    st.markdown("\n".join(lines), unsafe_allow_html=True)


    st.markdown("---")


    st.header("Shared Gene Analysis")


    gene_filter = st.text_input(
        "Search for a specific gene in the tables below "
        "(e.g., TP53)"
    ).strip().upper()


    genes_all_cancers = sorted(
        [
            gene
            for gene, cancers in g2c.items()
            if len(cancers) == total_selected_cancers
            and total_selected_cancers > 1
        ]
    )


    genes_some_cancers = sorted(
        [
            gene
            for gene, cancers in g2c.items()
            if 1 < len(cancers) < total_selected_cancers
        ]
    )


    genes_one_cancer = sorted(
        [
            gene
            for gene, cancers in g2c.items()
            if len(cancers) == 1
        ]
    )


    analysis_tabs = st.tabs(
        [
            "Genes in All Selected Cancer Pathways",
            "Genes in Multiple Selected Cancer Pathways",
            "Genes in One Selected Cancer Pathway"
        ]
    )


    with analysis_tabs[0]:

        st.subheader(
            ("Genes present in both " + join_names(sel_cancer) if total_selected_cancers == 2
             else "Genes present in all of " + join_names(sel_cancer, 6) if total_selected_cancers > 2
             else "Genes shared by all selected cancer pathways")
        )


        if total_selected_cancers <= 1:

            st.info(
                "Select at least two cancer pathways "
                "to perform a shared-gene comparison."
            )


        elif not genes_all_cancers:

            st.warning(
                "No genes were found to be common to all "
                "selected cancer pathways."
            )


        else:

            st.write(
                f"Found {len(genes_all_cancers)} genes "
                "common to all selected cancer pathways."
            )


            display_data = []


            for gene in genes_all_cancers:

                row = {

                    "Gene":
                        gene,

                    "Pathways":
                        ", ".join(
                            [
                                name
                                for name, genes
                                in p2g.items()
                                if gene in genes
                            ]
                        ),

                    **generate_icon_links(
                        gene
                    )
                }


                display_data.append(
                    row
                )


            df_display = pd.DataFrame(
                display_data
            ).sort_values(
                by="Gene"
            )


            if gene_filter:

                df_display = df_display[
                    df_display["Gene"]
                    .str.upper()
                    .str.contains(
                        gene_filter, regex=False
                    )
                ]


            cols_display = [
                "Gene",
                "Pathways",
                "Gene Cards",
                "NCBI",
                "ENSEMBL",
                "GEO"
            ]


            st.write(
                df_display[
                    cols_display
                ].to_html(
                    escape=False,
                    index=False
                ),
                unsafe_allow_html=True
            )


    with analysis_tabs[1]:

        st.subheader(
            ("Genes present in more than one, but not all, of " + join_names(sel_cancer, 6)
             if total_selected_cancers > 2
             else "Genes present in more than one, but not all, selected cancer pathways")
        )


        if not genes_some_cancers:

            st.info(
                "No genes were found to be shared by "
                "multiple selected cancer pathways."
            )


        else:

            st.write(
                f"Found {len(genes_some_cancers)} genes "
                "shared by multiple selected cancer pathways."
            )


            display_data = []


            for gene in genes_some_cancers:

                row = {

                    "Gene":
                        gene,

                    "Cancer Pathways":
                        ", ".join(
                            sorted(
                                g2c[gene]
                            )
                        ),

                    **generate_icon_links(
                        gene
                    )
                }


                display_data.append(
                    row
                )


            df_display = pd.DataFrame(
                display_data
            ).sort_values(
                by="Gene"
            )


            if gene_filter:

                df_display = df_display[
                    df_display["Gene"]
                    .str.upper()
                    .str.contains(
                        gene_filter, regex=False
                    )
                ]


            cols_display = [
                "Gene",
                "Cancer Pathways",
                "Gene Cards",
                "NCBI",
                "ENSEMBL",
                "GEO"
            ]


            st.write(
                df_display[
                    cols_display
                ].to_html(
                    escape=False,
                    index=False
                ),
                unsafe_allow_html=True
            )


    with analysis_tabs[2]:

        st.subheader(
            ("Genes unique to one of " + join_names(sel_cancer, 6) if total_selected_cancers > 1
             else "Genes in " + sel_cancer[0] if sel_cancer
             else "Genes unique to one selected cancer pathway")
        )


        if not genes_one_cancer:

            st.info(
                "No genes were found to be unique to "
                "a single selected cancer pathway."
            )


        else:

            st.write(
                f"Found {len(genes_one_cancer)} genes "
                "present in only one selected cancer pathway."
            )


            display_data = []


            for gene in genes_one_cancer:

                row = {

                    "Gene":
                        gene,

                    "Cancer Pathway":
                        list(
                            g2c[gene]
                        )[0],

                    **generate_icon_links(
                        gene
                    )
                }


                display_data.append(
                    row
                )


            df_display = pd.DataFrame(
                display_data
            ).sort_values(
                by="Cancer Pathway"
            )


            if gene_filter:

                df_display = df_display[
                    df_display["Gene"]
                    .str.upper()
                    .str.contains(
                        gene_filter, regex=False
                    )
                ]


            cols_display = [
                "Gene",
                "Cancer Pathway",
                "Gene Cards",
                "NCBI",
                "ENSEMBL",
                "GEO"
            ]


            st.write(
                df_display[
                    cols_display
                ].to_html(
                    escape=False,
                    index=False
                ),
                unsafe_allow_html=True
            )


    st.markdown("---")

    st.subheader("Download Data")


    if genes_all_cancers:

        download_data = []


        for gene in genes_all_cancers:

            row = {

                "Gene Name":
                    gene,

                "Pathways":
                    ", ".join(
                        [
                            name
                            for name, genes
                            in p2g.items()
                            if gene in genes
                        ]
                    ),

                "Cancer Pathways":
                    ", ".join(
                        sorted(
                            g2c[gene]
                        )
                    ),

                "Frequency (All Selected Pathways)":
                    gene_counts[gene],

                **generate_url_links(
                    gene
                )
            }


            download_data.append(
                row
            )


        df_download = pd.DataFrame(
            download_data
        )


        column_order = [

            "Gene Name",

            "Pathways",

            "Cancer Pathways",

            "Frequency (All Selected Pathways)",

            "GeneCards_URL",

            "NCBI_URL",

            "ENSEMBL_URL",

            "GEO_URL"
        ]


        df_download = (
            df_download[
                column_order
            ]
            .sort_values(
                by="Gene Name"
            )
        )


        csv_string = (
            df_download
            .to_csv(
                index=False
            )
            .encode("utf-8")
        )


        st.download_button(

            label=(
                "Download Genes Present in All "
                "Selected Cancer Pathways"
            ),

            data=csv_string,

            file_name=(
                "shared_genes_all_selected_cancers.csv"
            ),

            mime="text/csv",

            key="dl_all_cancers"
        )


    else:

        st.write(
            "No genes present in all selected "
            "cancer pathways are available for download."
        )


else:

    st.info(
        "Please select at least one pathway from "
        "the sidebar to begin."
    )


st.markdown("---")
st.header("Overview figures")
st.caption("A compound \u00d7 cancer heatmap and a map of the cancer, natural product and "
           "pharmaceutical pathways. Both use KEGG gene-pathway membership; shared genes "
           "suggest possible links, not demonstrated effects.")

if st.toggle("Build overview figures", value=False,
             help="Downloads all KEGG human gene-pathway links once (cached for a day)."):
    try:
        with st.spinner("Loading KEGG gene-pathway links..."):
            links = get_pathway_gene_links()
    except Exception as exc:
        st.error(f"Cannot load KEGG gene-pathway links: {exc}. Retry later.")
        st.stop()

    universe = len(set().union(*links.values()))
    np_pids = {p for c in natural_records for p in compound_pathway_ids[c]}
    chemo_pids = set(chemo_options.values())
    cancer_pids = set(cancer_options.values())
    role_colors = {
        "Cancer": "#D62728",
        "Natural product": "#228B22",
        "Pharmaceutical": "#0000CD",
        "Natural product + Pharmaceutical": "#17BECF",
        "Cancer + Pharmaceutical": "#9467BD",
        "Cancer + Natural product": "#FF7F0E",
        "Cancer + Natural product + Pharmaceutical": "#000000",
    }

    def role_of(p):
        roles = []
        if p in cancer_pids:
            roles.append("Cancer")
        if p in np_pids:
            roles.append("Natural product")
        if p in chemo_pids:
            roles.append("Pharmaceutical")
        return " + ".join(roles)

    chosen_pids = ({cancer_options[k] for k in sel_cancer}
                   | {chemo_options[k] for k in sel_chemo}
                   | {p for c in sel_natural for p in compound_pathway_ids[c]})

    heat_tab, sim_tab, map_tab = st.tabs(["Compound \u00d7 cancer heatmap",
                                          "Similarity map (cosine + MDS)",
                                          "Pathway network map"])

    with heat_tab:
        use_all_cancers = st.checkbox("Use all KEGG cancer pathways (not only the selected ones)",
                                      value=not sel_cancer, key="heat_all_cancers")
        cancers = list(cancer_options) if use_all_cancers or not sel_cancer else list(sel_cancer)
        only_selected = st.checkbox("Only the selected natural products", value=False,
                                    disabled=not sel_natural, key="heat_only_selected")
        compounds = list(sel_natural) if only_selected and sel_natural else list(natural_records)
        value_options = {
            "Fold enrichment": ("fold", "Fold enrichment"),
            "-log10 adjusted p-value": ("neglog", "-log10 FDR"),
            "Cosine similarity": ("cosine", "Cosine"),
            "Shared genes (count)": ("shared", "Shared genes"),
            "Shared genes as % of the compound's pathway genes": ("percent", "% of genes"),
        }
        value_mode = st.radio("Cell value", list(value_options), horizontal=True, key="heat_value")
        value_key, value_label = value_options[value_mode]

        compound_genes = {c: set().union(*(links.get(p, set()) for p in compound_pathway_ids[c]))
                          for c in compounds}
        stat_rows = []
        for c in compounds:
            for k in cancers:
                cancer_genes = links.get(cancer_options[k], set())
                st_ = overlap_stats(compound_genes[c], cancer_genes, universe)
                stat_rows.append({
                    "Compound": c, "Cancer pathway": k,
                    "Compound genes": len(compound_genes[c]), "Cancer pathway genes": len(cancer_genes),
                    "Shared genes": st_["shared"], "Expected by chance": round(st_["expected"], 2),
                    "Fold enrichment": round(st_["fold"], 2), "p-value": st_["p"],
                    "Cosine similarity": round(st_["cosine"], 3),
                    "percent": round(100 * st_["shared"] / len(compound_genes[c]), 1) if compound_genes[c] else 0.0,
                })
        stats_df = pd.DataFrame(stat_rows)

        if stats_df.empty:
            st.info("No compounds or cancer pathways to show.")
        else:
            stats_df["Adjusted p (FDR)"] = bh_adjust(stats_df["p-value"])
            stats_df["Significant (FDR < 0.05)"] = stats_df["Adjusted p (FDR)"] < 0.05
            stats_df["neglog"] = -np.log10(stats_df["Adjusted p (FDR)"].clip(lower=1e-300))
            column_for = {"fold": "Fold enrichment", "cosine": "Cosine similarity",
                          "shared": "Shared genes", "percent": "percent", "neglog": "neglog"}
            heat_df = stats_df.pivot(index="Compound", columns="Cancer pathway",
                                     values=column_for[value_key]).reindex(columns=cancers)
            sig_df = stats_df.pivot(index="Compound", columns="Cancer pathway",
                                    values="Significant (FDR < 0.05)").reindex(columns=cancers)
            order = (stats_df.groupby("Compound")["neglog"].sum().sort_values(ascending=False).index)
            heat_df = heat_df.loc[order]
            sig_df = sig_df.loc[order]
            star_text = np.where(sig_df.values, "\u2605", "")

            fig_h = go.Figure(go.Heatmap(
                z=heat_df.values, x=list(heat_df.columns), y=list(heat_df.index),
                text=star_text, texttemplate="%{text}", textfont=dict(size=11, color="black"),
                colorscale="YlOrRd", colorbar=dict(title=value_label),
                hovertemplate="<b>%{y}</b><br>%{x}<br>" + value_label + ": %{z:.3g}<extra></extra>"))
            fig_h.update_layout(
                title=f"Natural product pathways vs. cancer pathways: {value_mode.lower()} "
                      "(\u2605 = FDR < 0.05)",
                height=max(450, 22 * len(heat_df) + 220),
                yaxis=dict(autorange="reversed", automargin=True),
                xaxis=dict(tickangle=-45, automargin=True),
                margin=dict(l=10, r=10, t=60, b=10))
            st.plotly_chart(fig_h, width="stretch")
            n_sig = int(stats_df["Significant (FDR < 0.05)"].sum())
            st.write(f"{n_sig} of {len(stats_df)} compound\u2013cancer pairs are significant at FDR < 0.05 "
                     f"(hypergeometric test against {universe:,} KEGG-annotated human genes, "
                     "Benjamini\u2013Hochberg correction across all cells shown).")
            st.caption("Rows are sorted by overall significance. Use the camera icon above the figure "
                       "to save it as a PNG.")
            table = (stats_df.drop(columns=["percent", "neglog"])
                     .sort_values(["Adjusted p (FDR)", "Fold enrichment"], ascending=[True, False]))
            with st.expander("Statistics table for every compound\u2013cancer pair"):
                st.dataframe(table, width="stretch", hide_index=True, column_config={
                    "p-value": st.column_config.NumberColumn(format="%.2e"),
                    "Adjusted p (FDR)": st.column_config.NumberColumn(format="%.2e")})
            c1, c2 = st.columns(2)
            c1.download_button("Download heatmap values", heat_df.to_csv().encode(),
                               "compound_cancer_heatmap.csv", "text/csv")
            c2.download_button("Download enrichment statistics", table.to_csv(index=False).encode(),
                               "compound_cancer_enrichment.csv", "text/csv")

    with sim_tab:
        sim_pids = sorted((np_pids | chemo_pids | cancer_pids) & set(links))
        n_sim = len(sim_pids)
        if n_sim < 3:
            st.info("Not enough pathways to build the similarity map.")
        else:
            sizes = np.array([len(links[p]) for p in sim_pids], dtype=float)
            inter = np.zeros((n_sim, n_sim))
            for i in range(n_sim):
                for j in range(i, n_sim):
                    inter[i, j] = inter[j, i] = len(links[sim_pids[i]] & links[sim_pids[j]])
            cosine = inter / np.sqrt(np.outer(sizes, sizes))
            np.fill_diagonal(cosine, 1.0)
            dist = np.sqrt(np.clip(2 * (1 - cosine), 0, None))

            col_a, col_b = st.columns(2)
            dims = 3 if col_a.radio("View", ["2D", "3D"], horizontal=True, key="sim_dims") == "3D" else 2
            sim_labels = col_b.checkbox("Show pathway names", value=False, key="sim_labels")
            start_coords, explained = classical_mds(dist, dims)
            classical_stress = kruskal_stress(dist, start_coords)
            coords = smacof_refine(dist, start_coords)
            stress = kruskal_stress(dist, coords)

            hover = []
            for i, p in enumerate(sim_pids):
                nearest = [j for j in np.argsort(-cosine[i]) if j != i][:3]
                near_text = "<br>".join(f"&nbsp;&nbsp;{pid_to_name.get(sim_pids[j], sim_pids[j])}: "
                                        f"{cosine[i, j]:.2f}" for j in nearest)
                comps = compounds_by_pid.get(p, [])
                hover.append(f"<b>{pid_to_name.get(p, p)}</b> ({p})<br>Type: {role_of(p)}"
                             f"<br>Genes: {len(links[p])}<br>Most similar (cosine):<br>{near_text}"
                             + (f"<br>Natural products: {join_names(comps, 6)}" if comps else ""))

            fig_s = go.Figure()
            for role, color in role_colors.items():
                idx = [i for i, p in enumerate(sim_pids) if role_of(p) == role]
                if not idx:
                    continue
                marker = dict(size=[min(30, 7 + sizes[i] ** 0.5) for i in idx], color=color,
                              line=dict(width=[3 if sim_pids[i] in chosen_pids else 0.8 for i in idx],
                                        color="black"))
                common = dict(name=role, mode="markers+text" if sim_labels else "markers",
                              text=[pid_to_name.get(sim_pids[i], sim_pids[i])[:28] for i in idx]
                              if sim_labels else None,
                              textposition="top center", textfont=dict(size=9),
                              hovertext=[hover[i] for i in idx], hoverinfo="text")
                if dims == 3:
                    marker["size"] = [s_ * 0.6 for s_ in marker["size"]]
                    marker["line"] = dict(width=1, color="black")
                    fig_s.add_trace(go.Scatter3d(x=coords[idx, 0], y=coords[idx, 1], z=coords[idx, 2],
                                                 marker=marker, **common))
                else:
                    fig_s.add_trace(go.Scatter(x=coords[idx, 0], y=coords[idx, 1], marker=marker, **common))

            axis = dict(showgrid=True, gridcolor="#eee", zeroline=False, showticklabels=False,
                        title="")
            fig_s.update_layout(
                title="Pathway similarity map: distance reflects cosine similarity of gene sets",
                legend=dict(title="Pathway type", x=1.01, y=1, xanchor="left", yanchor="top",
                            bgcolor="rgba(255,255,255,0.9)", bordercolor="#ccc", borderwidth=1),
                plot_bgcolor="white", hovermode="closest", height=800,
                margin=dict(l=5, r=260, t=60, b=20))
            if dims == 3:
                fig_s.update_layout(scene=dict(xaxis=axis, yaxis=axis, zaxis=axis))
            else:
                fig_s.update_layout(xaxis=axis, yaxis=dict(**axis, scaleanchor="x", scaleratio=1))
            st.plotly_chart(fig_s, width="stretch")

            quality = ("good" if stress < 0.1 else "fair" if stress < 0.2 else "approximate")
            st.write(f"{n_sim} pathways. Each pathway is a 0/1 vector over {universe:,} genes; "
                     "distance = \u221a(2(1 \u2212 cosine)), placed by metric multidimensional "
                     f"scaling (SMACOF, started from classical MDS). Kruskal stress in {dims}D = "
                     f"{stress:.2f} ({quality} fit; classical MDS alone: {classical_stress:.2f}). "
                     "Thick outlines mark pathways in your current selection.")
            st.caption("Closer pathways share more genes relative to their sizes. Most pathways share "
                       "few genes, so a flat map cannot show every distance exactly; the stress value "
                       "reports how much distortion there is, and the 3D view keeps more of it.")

            names = [f"{pid_to_name.get(p, p)} ({p})" for p in sim_pids]
            leaf_order = leaves_list(linkage(squareform(dist, checks=False), method="average"))
            ordered = [names[i] for i in leaf_order]
            with st.expander("Cosine similarity matrix (clustered)"):
                fig_c = go.Figure(go.Heatmap(
                    z=cosine[np.ix_(leaf_order, leaf_order)], x=ordered, y=ordered,
                    colorscale="Blues", zmin=0, zmax=1, colorbar=dict(title="Cosine"),
                    hovertemplate="%{y}<br>%{x}<br>Cosine: %{z:.3f}<extra></extra>"))
                fig_c.update_layout(height=max(600, 11 * n_sim + 250),
                                    xaxis=dict(showticklabels=False),
                                    yaxis=dict(autorange="reversed", tickfont=dict(size=8),
                                               automargin=True),
                                    margin=dict(l=10, r=10, t=30, b=10))
                st.plotly_chart(fig_c, width="stretch")
                st.caption("Rows and columns are ordered by hierarchical clustering (average linkage), "
                           "so similar pathways sit next to each other.")

            pair_rows = [{"Pathway A": names[i], "Pathway B": names[j],
                          "Type A": role_of(sim_pids[i]), "Type B": role_of(sim_pids[j]),
                          "Shared genes": int(inter[i, j]),
                          "Cosine similarity": round(float(cosine[i, j]), 3)}
                         for i in range(n_sim) for j in range(i + 1, n_sim) if inter[i, j]]
            pairs_df = pd.DataFrame(pair_rows).sort_values("Cosine similarity", ascending=False)
            st.subheader("Most similar pathway pairs")
            st.dataframe(pairs_df.head(25), width="stretch", hide_index=True)
            m1, m2, m3 = st.columns(3)
            m1.download_button("Download all pathway pairs", pairs_df.to_csv(index=False).encode(),
                               "pathway_cosine_pairs.csv", "text/csv")
            m2.download_button("Download cosine matrix",
                               pd.DataFrame(cosine, index=names, columns=names).to_csv().encode(),
                               "pathway_cosine_matrix.csv", "text/csv")
            m3.download_button("Download map coordinates",
                               pd.DataFrame(coords, index=names,
                                            columns=[f"MDS{d + 1}" for d in range(dims)]).to_csv().encode(),
                               "pathway_mds_coordinates.csv", "text/csv")

    with map_tab:
        np_pids = {p for c in natural_records for p in compound_pathway_ids[c]}
        chemo_pids = set(chemo_options.values())
        cancer_pids = set(cancer_options.values())
        pids = sorted((np_pids | chemo_pids | cancer_pids) & set(links))
        missing = sorted((np_pids | chemo_pids | cancer_pids) - set(links))

        compounds_by_pid = {}
        for c in natural_records:
            for p in compound_pathway_ids[c]:
                compounds_by_pid.setdefault(p, []).append(c)

        def pathway_role(p):
            roles = []
            if p in cancer_pids:
                roles.append("Cancer")
            if p in np_pids:
                roles.append("Natural product")
            if p in chemo_pids:
                roles.append("Pharmaceutical")
            return " + ".join(roles)

        role_colors = {
            "Cancer": "#D62728",
            "Natural product": "#228B22",
            "Pharmaceutical": "#0000CD",
            "Natural product + Pharmaceutical": "#17BECF",
            "Cancer + Pharmaceutical": "#9467BD",
            "Cancer + Natural product": "#FF7F0E",
            "Cancer + Natural product + Pharmaceutical": "#000000",
        }

        min_jaccard = st.slider(
            "Minimum gene overlap to draw a link (Jaccard index)", 0.02, 0.5, 0.10, 0.01,
            key="map_min_jaccard",
            help="Jaccard index = shared genes / genes in either pathway. Higher values show "
                 "only strongly overlapping pathways.")
        show_labels = st.checkbox("Show pathway names on the map", value=False, key="map_labels")
        hide_unlinked = st.checkbox("Hide pathways with no links at this threshold", value=False,
                                    key="map_hide_unlinked")

        selected_pids = ({cancer_options[k] for k in sel_cancer}
                         | {chemo_options[k] for k in sel_chemo}
                         | {p for c in sel_natural for p in compound_pathway_ids[c]})

        M = nx.Graph()
        M.add_nodes_from(pids)
        edge_rows = []
        for i, a in enumerate(pids):
            for b in pids[i + 1:]:
                inter = len(links[a] & links[b])
                if not inter:
                    continue
                jac = inter / len(links[a] | links[b])
                if jac >= min_jaccard:
                    M.add_edge(a, b, weight=jac)
                    edge_rows.append({"Pathway A": f"{a} {pid_to_name.get(a, '')}",
                                      "Pathway B": f"{b} {pid_to_name.get(b, '')}",
                                      "Shared genes": inter, "Jaccard index": round(jac, 3)})

        if hide_unlinked:
            M.remove_nodes_from([p for p in list(M.nodes) if M.degree(p) == 0])
            pids = [p for p in pids if p in M]

        mpos = nx.spring_layout(M, weight="weight", k=0.35, iterations=200, seed=42)

        fig_m = go.Figure()
        for low, high, width, name in [(0, 0.2, 0.5, "Weak overlap"),
                                       (0.2, 0.4, 1.5, "Moderate overlap"),
                                       (0.4, 1.01, 3.0, "Strong overlap")]:
            ex, ey = [], []
            for a, b, d in M.edges(data=True):
                if low <= d["weight"] < high:
                    ex += [mpos[a][0], mpos[b][0], None]
                    ey += [mpos[a][1], mpos[b][1], None]
            if ex:
                fig_m.add_trace(go.Scatter(x=ex, y=ey, mode="lines", name=name,
                                           line=dict(color="#999", width=width),
                                           hoverinfo="skip", legendgroup="Links",
                                           legendgrouptitle_text="Links (shared genes)"))

        for role, color in role_colors.items():
            members = [p for p in pids if pathway_role(p) == role]
            if not members:
                continue
            hover = []
            for p in members:
                comps = compounds_by_pid.get(p, [])
                comp_text = ", ".join(comps[:8]) + (f" and {len(comps) - 8} more" if len(comps) > 8 else "")
                hover.append(f"<b>{pid_to_name.get(p, p)}</b> ({p})<br>Type: {role}"
                             f"<br>Genes: {len(links[p])}<br>Linked pathways: {M.degree(p)}"
                             + (f"<br>Natural products: {comp_text}" if comps else ""))
            fig_m.add_trace(go.Scatter(
                x=[mpos[p][0] for p in members], y=[mpos[p][1] for p in members],
                mode="markers+text" if show_labels else "markers",
                text=[pid_to_name.get(p, p)[:28] for p in members] if show_labels else None,
                textposition="top center", textfont=dict(size=9),
                hovertext=hover, hoverinfo="text", name=role,
                legendgroup="Pathways", legendgrouptitle_text="Pathway type",
                marker=dict(
                    size=[min(32, 7 + len(links[p]) ** 0.5) for p in members],
                    color=color,
                    line=dict(width=[3 if p in selected_pids else 0.8 for p in members],
                              color="black"))))

        fig_m.update_layout(
            title="Cancer, natural product and pharmaceutical pathway map",
            showlegend=True,
            legend=dict(x=1.01, y=1, xanchor="left", yanchor="top",
                        bgcolor="rgba(255,255,255,0.9)", bordercolor="#ccc", borderwidth=1),
            xaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
            yaxis=dict(showgrid=False, zeroline=False, showticklabels=False),
            plot_bgcolor="white", hovermode="closest", height=800,
            margin=dict(l=5, r=260, t=60, b=20))
        st.plotly_chart(fig_m, width="stretch")

        st.write(f"{len(pids)} pathways and {M.number_of_edges()} links at Jaccard \u2265 "
                 f"{min_jaccard:.2f}. Larger dots have more genes; thick black outlines mark "
                 "pathways in your current sidebar selection.")
        st.caption("Pathways close together share many genes. Position comes from the layout "
                   "algorithm and is not a quantitative distance. This focused map covers the "
                   "cancer, natural product and pharmaceutical pathways; the same method can "
                   "extend to all KEGG human pathways.")
        if missing:
            st.caption("Not found in KEGG gene-pathway links: " + ", ".join(missing))

        node_df = pd.DataFrame([{
            "KEGG pathway": p, "Pathway name": pid_to_name.get(p, ""), "Type": pathway_role(p),
            "Genes": len(links[p]), "Linked pathways": M.degree(p),
            "Natural products": ", ".join(compounds_by_pid.get(p, []))} for p in pids])
        c1, c2 = st.columns(2)
        c1.download_button("Download map pathways", node_df.to_csv(index=False).encode(),
                           "pathway_map_nodes.csv", "text/csv")
        c2.download_button("Download map links", pd.DataFrame(edge_rows).to_csv(index=False).encode(),
                           "pathway_map_links.csv", "text/csv")

    with st.expander("Methods text for the paper"):
        st.markdown(
            "Each KEGG human pathway was represented by its set of member genes, retrieved from the "
            "KEGG REST API. For each natural product, genes from all KEGG pathways listed for it in "
            "the curated dataset were pooled. The significance of the overlap between a natural "
            "product's genes and each cancer pathway was assessed with a one-sided hypergeometric "
            f"test, using all {universe:,} KEGG-annotated human genes as the background, and p-values "
            "were adjusted for multiple testing with the Benjamini\u2013Hochberg procedure (FDR < 0.05 "
            "considered significant). Fold enrichment was calculated as the observed number of shared "
            "genes divided by the number expected by chance. To compare pathways independently of "
            "their size, each pathway was represented as a binary gene vector and pairwise cosine "
            "similarity was computed. Cosine similarities were converted to Euclidean distances, "
            "d = \u221a(2(1 \u2212 cos)), and pathways were embedded in two or three dimensions with "
            "metric multidimensional scaling (SMACOF, initialized with classical MDS); embedding "
            "quality is reported as Kruskal stress-1.")
