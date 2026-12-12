"""Load the frozen Tier 1 settings before any projection."""
import os
import shutil
from pathlib import Path

try:
    import tomllib
except ModuleNotFoundError:
    import tomli as tomllib

DEFAULTS = Path(__file__).with_name("defaults.toml")


def executable(tool, override=None):
    """Respect explicit choices, including errors. Never try another binary on failure."""
    name = override if override is not None else os.environ.get("SVLOFAUDIT_" + tool.upper(), tool)
    if not name:
        raise ValueError(f"Empty executable for {tool}")
    name = os.path.expanduser(os.fspath(name))
    found = shutil.which(name)
    return os.path.abspath(found) if found else name


def read(path=DEFAULTS, *, miniprot_bin=None, minimap2_bin=None):
    with Path(path).open("rb") as stream:
        cfg = tomllib.load(stream)
    mp, prot, w = cfg["miniprot"], cfg["protein"], cfg["windows"]
    if (mp["p"], mp["max_secondary"], mp["outn"], mp["outs"], mp["outc"]) != (0.3, 10, 10, 0.3, 0.0):
        raise ValueError("Tier 1 requires explicit miniprot filters -p 0.30 -N 10 --outn 10 --outs 0.30 --outc 0")
    if (w["max_locus_gap_bp"], w["locus_gap_flank_bp"]) != (0, 2000):
        raise ValueError("Tier 1 requires an N-free body and both breakpoint neighborhoods")
    if (prot["intact_min_ref_coverage"], prot["indel_min_ref_coverage"],
        prot["cryptic_min_ref_coverage"], prot["max_inframe_loss_fraction"]) != (.98, .90, .90, .10):
        raise ValueError("Unexpected protein integrity thresholds")
    if cfg["orf"]["translation_table"] != 1 or not cfg["splice"]["require_independent_rna"]:
        raise ValueError("Only table 1 and independent RNA evidence are supported")
    if (prot["indel_min_query_coverage"], prot["cryptic_min_query_coverage"],
        prot["intact_min_query_coverage"], prot["max_net_change_fraction"]) != (.9, .9, .98, .10):
        raise ValueError("Invalid symmetric coverage / length gates")
    if cfg["minimap2"].get("no_hash_name", True) is not True:
        raise ValueError("The deterministic anchor policy requires --no-hash-name")
    if cfg["minimap2"]["competitor_score_ratio"] != 0.95 or prot["competing_projection_ratio"] != 0.95:
        raise ValueError("Competing copies or anchors must be reported at 0.95")
    sp = cfg["splice"]
    floor, gray, libraries = (sp[k] for k in ("min_spliceable_intron_bp",
        "shortened_intron_grayzone_bp", "min_short_intron_libraries"))
    if (not all(type(x) is int for x in (floor, gray, libraries))
            or not 0 < floor < gray or libraries < 2):
        raise ValueError("Invalid intron review thresholds or independent library count")
    if cfg.get("isoforms", {}).get("phase_policy","strict") not in ("strict","strict_unique_clean_orf"):
        raise ValueError("Invalid phase policy")
    count = sp.get("min_de_novo_libraries",2)
    if (type(sp.get("de_novo_intron_splicing",False)) is not bool
            or type(count) is not int or count < 2
            or any(not .90 <= sp.get("min_de_novo_"+side+"_coverage",.9) <= 1
                   for side in ("ref","query"))):
        raise ValueError("Invalid RNA-only intron gain thresholds")
    retry = cfg.get("cds_edges", {})
    limit = retry.get("max_gap_bp", 5)
    if (type(retry.get("enabled", False)) is not bool or type(limit) is not int
            or not 1 <= limit <= 5 or (retry.get("enabled") and "max_gap_bp" not in retry)):
        raise ValueError("CDS edge gaps must be between 1 and 5 bp")
    mp["executable"] = executable("miniprot", miniprot_bin)
    cfg["minimap2"]["executable"] = executable("minimap2", minimap2_bin)
    return cfg
