#!/usr/bin/env python3
"""Convert publication-level aggregate FCC monitoring evidence, without inventing samples."""
import argparse,gzip,hashlib,json,re
from pathlib import Path
from urllib.parse import quote
import pyarrow.parquet as pq
BASE="https://biobricks.ai/food-contact-exposure-rdf/";RDF="http://www.w3.org/1999/02/22-rdf-syntax-ns#";RDFS="http://www.w3.org/2000/01/rdf-schema#";DCT="http://purl.org/dc/terms/";PROV="http://www.w3.org/ns/prov#";SCHEMA="https://schema.org/";SKOS="http://www.w3.org/2004/02/skos/core#";OWL="http://www.w3.org/2002/07/owl#";IAO="http://purl.obolibrary.org/obo/IAO_0000027";MEAS="http://purl.obolibrary.org/obo/IAO_0000109";DOI="https://doi.org/10.1038/s41370-024-00718-2";CAS_RE=re.compile(r"^\d{2,7}-\d{2}-\d$")
COUNTS={"fccmigex_entries_detected_yes":"FCCmigex detected-entry count","fcchumon_entries_monitored_yes":"FCChumon monitored-entry count","fcchumon_entries_detection_yes":"FCChumon detected-entry count","studies_found_in_literature_search":"literature-search result count","eligible_studies:_fcc_monitored_yes":"eligible monitoring-study count","studies_reporting:_fcc_detected_yes":"detection-reporting study count"}
def v(x):s="" if x is None else str(x).strip();return s if s and s.lower() not in {"nan","none","null"} else None
def tr(s,p,o,iri=False):return f"<{s}> <{p}> "+(f"<{o}>" if iri else json.dumps(str(o),ensure_ascii=False))+" .\n"
def valid_cas(x):
 if not x or not CAS_RE.fullmatch(x):return False
 d=x.replace('-','');return sum(int(c)*i for i,c in enumerate(reversed(d[:-1]),1))%10==int(d[-1])
def convert(src,out):
 out.mkdir(parents=True,exist_ok=True);total={"source_rows":0,"represented_rows":0,"source_nonempty_cells":0,"mapped_nonempty_cells":0,"aggregate_count_datums":0,"tables":{}}
 with gzip.open(out/"food-contact-exposure.nt.gz","wt") as sem,gzip.open(out/"food-contact-exposure.source.nt.gz","wt") as ev:
  for path in sorted(src.glob("*.parquet")):
   pf=pq.ParquetFile(path);ts={"source_rows":pf.metadata.num_rows,"represented_rows":0,"source_fields":len(pf.schema.names),"fields_dispositioned":len(pf.schema.names)};total["source_rows"]+=pf.metadata.num_rows
   for n,row in enumerate(x for b in pf.iter_batches() for x in b.to_pylist()):
    cas=v(row.get("cas"));key=hashlib.sha256((path.stem+str(n)+str(cas)).encode()).hexdigest()[:20];rec=BASE+f"record/{path.stem}/{key}";chem=BASE+("substance/cas/"+cas if valid_cas(cas) else "substance/record/"+key);lines=[tr(rec,RDF+"type",IAO,True),tr(rec,RDFS+"label",f"{path.stem} aggregate evidence for {v(row.get('chemical_name')) or cas}"),tr(rec,PROV+"wasDerivedFrom",DOI,True),tr(rec,DCT+"isPartOf",BASE+"supplement/"+path.stem,True),tr(rec,SCHEMA+"about",chem,True),tr(rec,SKOS+"scopeNote","Publication-level aggregate monitoring/detection evidence; no individual sample, material, analytical method, or person-level exposure is asserted.")]
    if v(row.get("chemical_name")):lines.append(tr(chem,RDFS+"label",v(row["chemical_name"])))
    if valid_cas(cas):lines += [tr(chem,SKOS+"exactMatch","https://identifiers.org/cas/"+cas,True),tr(chem,OWL+"sameAs","https://identifiers.org/cas/"+cas,True)]
    for col,label in COUNTS.items():
     if v(row.get(col)) is not None:
      m=rec+"/count/"+quote(col,safe='');lines += [tr(m,RDF+"type",MEAS,True),tr(m,RDFS+"label",label),tr(m,SCHEMA+"about",chem,True),tr(m,SCHEMA+"value",v(row[col])),tr(m,SCHEMA+"unitCode","count"),tr(m,SCHEMA+"measurementTechnique",BASE+"aggregate/"+quote(col,safe=''),True),tr(m,PROV+"wasDerivedFrom",rec,True)];total["aggregate_count_datums"]+=1
    evidence=list(lines);non=0
    for col,x in row.items():
     if v(x) is not None:non+=1;evidence.append(tr(rec,BASE+"source-column/"+path.stem+"/"+quote(col,safe=''),v(x)))
    sem.write(''.join(lines));ev.write(''.join(evidence));ts["represented_rows"]+=1;total["represented_rows"]+=1;total["source_nonempty_cells"]+=non;total["mapped_nonempty_cells"]+=non
   ts["row_coverage"]=1;ts["field_disposition_coverage"]=1;total["tables"][path.stem]=ts
 total["row_coverage"]=total["represented_rows"]/total["source_rows"];total["mapped_cell_coverage"]=total["mapped_nonempty_cells"]/total["source_nonempty_cells"]
 (out/"coverage.json").write_text(json.dumps(total,indent=2)+"\n");return total
if __name__=="__main__":
 p=argparse.ArgumentParser();p.add_argument("source",type=Path);p.add_argument("output",type=Path);a=p.parse_args();print(json.dumps(convert(a.source,a.output),indent=2))
