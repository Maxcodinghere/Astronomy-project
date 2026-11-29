"""
00_fetch_archive_params.py   (OPTIONAL - needs internet + astroquery)

Fetch the planet/star numbers for your target from the NASA Exoplanet Archive and
save them to data/target_overrides.json, which config.get_target() then uses.
If this fails, just type the numbers into config.TARGETS by hand from the website.
Either way: record the reference (paper) for every value in your results log.

NOTE: this script could not be tested offline when the project was written.
"""
from _common import *
from config import get_target, DATA_RAW
import json


def main():
    args = parse_args("Fetch parameters from the NASA Exoplanet Archive")
    t = get_target(args.target)
    from astroquery.ipac.nexsci.nasa_exoplanet_archive import NasaExoplanetArchive
    tab = NasaExoplanetArchive.query_criteria(
        table="pscomppars", where=f"pl_name='{t['planet']}'",
        select="pl_name,pl_orbper,pl_ratror,pl_ratdor,pl_orbincl,st_mass,st_rad,pl_bmassj,pl_radj,pl_trandur,pl_tranmid")
    if len(tab) == 0:
        raise SystemExit(f"{t['planet']} not found in the archive.")
    row = tab[0]

    def val(name):
        v = row[name]
        return None if getattr(v, "mask", False) else float(getattr(v, "value", v))

    new = {"period_days": val("pl_orbper"), "k": val("pl_ratror"), "a_over_rs": val("pl_ratdor"),
           "incl_deg": val("pl_orbincl"), "ms_msun": val("st_mass"), "rs_rsun": val("st_rad"),
           "mp_mjup": val("pl_bmassj"), "rp_rjup": val("pl_radj")}
    new = {k: v for k, v in new.items() if v is not None}
    print("Archive values (check them!):")
    for k, v in new.items():
        print(f"  {k:12s} {v}")
    path = ROOT / "data" / "target_overrides.json"
    allv = json.loads(path.read_text()) if path.exists() else {}
    allv[t["key"]] = new
    path.write_text(json.dumps(allv, indent=2))
    (DATA_RAW / f"{t['key']}_archive_row.txt").write_text(str(row))
    print("saved", path)


if __name__ == "__main__":
    main()
