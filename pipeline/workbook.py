import sys,time,csv,os
from pathlib import Path as P
m=P(sys.argv[1]);tabs={'NEN change':m/'NEN_comparison.csv','NEN hits':m/'NEN_significance.csv','Class contrasts':m/'paired_comparison.csv','Pathways':m/'pathway_comparison.csv','Paired genes':m/'current_paired/time.csv','Mouse pairs':m/'current_paired/pairs.csv'}
import zipfile,xml.etree.ElementTree as ET
from xml.sax.saxutils import escape
ns='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
rel='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
def relationships(rows):return '<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'+''.join(f'<Relationship Id="rId{i}" Type="{rel}/{k}" Target="{p}"/>' for i,(k,p) in enumerate(rows,1))+'</Relationships>'
def col(i):return (col(i//26-1) if i>=26 else '')+chr(65+i%26)
with zipfile.ZipFile(m/'Expression_and_pathways.xlsx','w',8) as z:
 w=z.writestr
 w('_rels/.rels',relationships([('officeDocument','xl/workbook.xml')]))
 w('xl/_rels/workbook.xml.rels',relationships([('worksheet',f'worksheets/sheet{i}.xml') for i in range(1,7)]+[('styles','styles.xml')]))
 w('xl/workbook.xml',f'<workbook xmlns="{ns}" xmlns:r="{rel}"><sheets>'+''.join(f'<sheet name="{k}" sheetId="{i}" r:id="rId{i}"/>' for i,k in enumerate(tabs,1))+'</sheets></workbook>')
 w('[Content_Types].xml','<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/>'+''.join(f'<Override PartName="/xl/{p}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.{k}+xml"/>' for p,k in [('workbook','sheet.main'),('styles','styles')]+[(f'worksheets/sheet{i}','worksheet') for i in range(1,7)])+'</Types>')
 w('xl/styles.xml',f'<styleSheet xmlns="{ns}"><fonts count="2"><font><sz val="10"/><name val="Calibri"/></font><font><b/><color rgb="FFFFFFFF"/><sz val="11"/><name val="Calibri"/></font></fonts><fills count="4"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill>'+''.join(f'<fill><patternFill patternType="solid"><fgColor rgb="FF{v}"/></patternFill></fill>' for v in ['14394B','EAF5F5'])+'</fills><borders count="1"><border/></borders><cellStyleXfs count="1"><xf numFmtId="0" fontId="0" fillId="0" borderId="0"/></cellStyleXfs><cellXfs count="3">'+''.join(f'<xf numFmtId="0" fontId="{i}" fillId="{f}" borderId="0" xfId="0" applyFont="1" applyFill="1"/>' for i,f in [(0,0),(1,2),(0,3)])+'</cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>')
 for i,p in enumerate(tabs.values(),1):
  rows=list(csv.reader(p.open()));end=col(len(rows[0])-1)+str(len(rows))
  cols=''.join(f'<col min="{j+1}" max="{j+1}" width="{min(72,max(13,max(len(r[j]) for r in rows)+4))}" customWidth="1"/>' for j in range(len(rows[0])))
  xml=[f'<worksheet xmlns="{ns}"><dimension ref="A1:{end}"/><sheetViews><sheetView workbookViewId="0"><pane xSplit="1" ySplit="1" topLeftCell="B2" activePane="bottomRight" state="frozen"/></sheetView></sheetViews><cols>{cols}</cols><sheetData>']
  for l,row in enumerate(rows,1):
   xml.append(f'<row r="{l}" ht="{26 if l==1 else 19}" customHeight="1">')
   for j,x in enumerate(row):
    tag=f'<c r="{col(j)}{l}" s="{1 if l==1 else 2*(l%2)}"'
    xml.append(tag+(f'><v>{x}</v></c>' if x.split('e-')[0].replace('.','',1).lstrip('-').isdigit() and rows[0][j]!='mask' else f' t="inlineStr"><is><t>{escape(x)}</t></is></c>'))
   xml.append('</row>')
  w(f'xl/worksheets/sheet{i}.xml',''.join(xml)+f'</sheetData><autoFilter ref="A1:{end}"/></worksheet>')
with zipfile.ZipFile(m/'Expression_and_pathways.xlsx') as z:
 for i,p in enumerate(tabs.values(),1):
  rs=ET.fromstring(z.read(f'xl/worksheets/sheet{i}.xml')).findall('.//{*}row')
  assert [[ ''.join(c.itertext()) for c in row] for row in rs]==list(csv.reader(p.open()))
