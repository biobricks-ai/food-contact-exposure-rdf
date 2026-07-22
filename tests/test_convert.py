import gzip,importlib.util,json
from pathlib import Path
R=Path(__file__).parents[1];spec=importlib.util.spec_from_file_location("c",R/"stages/convert.py");m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);SRC=Path("/mnt/raid2/biobricks/nature-evidence-for-widespread-human/brick")
def test_full_coverage(tmp_path):
 c=m.convert(SRC,tmp_path);assert c["source_rows"]==410 and c["represented_rows"]==410 and c["row_coverage"]==c["mapped_cell_coverage"]==1;assert all(x["field_disposition_coverage"]==1 for x in c["tables"].values())
def test_n_hexane_is_aggregate_not_person_exposure(tmp_path):
 m.convert(SRC,tmp_path);x=gzip.open(tmp_path/"food-contact-exposure.nt.gz","rt").read();assert "https://identifiers.org/cas/110-54-3" in x and "Publication-level aggregate" in x;assert "schema.org/Person" not in x and "person-level exposure is asserted" in x;assert '"8"' in x and '"0"' in x
def test_units_provenance_and_no_hazard_promotion(tmp_path):
 m.convert(SRC,tmp_path);x=gzip.open(tmp_path/"food-contact-exposure.nt.gz","rt").read();assert "10.1038/s41370-024-00718-2" in x and "unitCode" in x and "IAO_0000109" in x;assert "hazard_rating" not in x
def test_reports():
 assert json.loads((R/"health/license.json").read_text())["status"]=="pass-with-attribution";assert json.loads((R/"health/field-disposition.json").read_text())["all_fields_dispositioned"]
