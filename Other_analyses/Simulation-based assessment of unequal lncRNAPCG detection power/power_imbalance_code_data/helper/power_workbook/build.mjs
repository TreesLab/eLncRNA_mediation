import fs from 'node:fs/promises';
import path from 'node:path';
import {fileURLToPath} from 'node:url';
import {createHash} from 'node:crypto';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';

const root=process.argv[2];
if(!root)throw new Error('Provide completed study root');
const outputPath=process.argv[3]??path.join(root,'power_imbalance_results.xlsx');
const source=JSON.parse(await fs.readFile(path.join(root,'reproducibility/workbook_data.json'),'utf8'));
const here=path.dirname(fileURLToPath(import.meta.url));
const labels=JSON.parse(await fs.readFile(path.join(here,'../english_workbook_labels.json'),'utf8'));
const wb=Workbook.create();
const names=labels.names;
const preferred=['Full_summary','Pooled_accuracy','Pooled_accuracy_differences','Full_statistics','QTL_power','QTL_paired_differences','Full_paired_differences','Background_sensitivity',
 'Full_replicates','QTL_replicates','Measurement_audit'];
const previews=path.join(here,'previews');
await fs.mkdir(previews,{recursive:true});
const english={};
let tableNumber=0;
for(const id of preferred){
 const data=source[id]; if(!data)continue;
 const s=wb.worksheets.add(names[id]);s.showGridLines=false;
 const headings=data.columns.map(h=>{
   if(!labels.headers[h])throw new Error(`Missing English header: ${h}`);
   if(h==='estimate'&&id==='Pooled_accuracy')return 'Pooled directional accuracy';
   if(h==='estimate'&&id==='Pooled_accuracy_differences')return 'Change in pooled directional accuracy';
   if(h==='mean'&&['Full_paired_differences','QTL_paired_differences','Background_sensitivity'].includes(id))return 'Mean paired change';
   return labels.headers[h];
 });
 const translated=data.rows.map(r=>r.map((v,j)=>{
   if(v===null)return 'NA';if(typeof v!=='string')return v;
   if(data.columns[j]==='metric'){
     if(!labels.headers[v])throw new Error(`Missing English metric: ${v}`);
     return labels.headers[v];
   }
   return labels.values[v]??v;
 }));
 english[id]={sheet:names[id],columns:headings,rows:translated};
 const matrix=[headings,...translated];
 const rows=matrix.length,cols=data.columns.length,start=4;
 s.getCell(1,0).values=[[names[id]]];
 s.getCell(1,0).format.font={name:'Arial',size:14,bold:true,color:'#000000'};
 const noteRange=s.getRangeByIndexes(2,0,1,Math.min(data.columns.length,7));noteRange.merge();
 s.getCell(2,0).values=[[labels.notes[id]]];
 noteRange.format={font:{name:'Arial',size:10,italic:true,color:'#4b5563'},wrapText:true,rowHeight:36,verticalAlignment:'center'};
 const area=s.getRangeByIndexes(start,0,rows,cols);
 area.values=matrix;area.format.font={name:'Arial',size:10,color:'#18212c'};
 area.format.verticalAlignment='center';area.format.rowHeight=23;
 s.getRangeByIndexes(start+1,0,rows-1,cols).format.rowHeight=id==='Full_summary'?30:38;
 const header=s.getRangeByIndexes(start,0,1,cols);
 header.format={fill:'#24496b',font:{name:'Arial',size:10,bold:true,color:'#FFFFFF'},
   wrapText:true,horizontalAlignment:'center',verticalAlignment:'center',rowHeight:64};
 s.tables.add(`A5:${column(cols)}${rows+4}`,true,`PowerTable${++tableNumber}`);
 // Use explicit bounded columns; no merge or string conversion of numerical data.
 for(let j=0;j<cols;j++){
   const range=s.getRangeByIndexes(start,j,rows,1),name=data.columns[j];
   const sample=data.rows.find(r=>r[j]!==null)?.[j];
   const numeric=typeof sample==='number';
   range.format.columnWidth=numeric?18:(j<2?27:24);
   if(['case','真實關係'].includes(name))range.format.columnWidth=36;
   if(['condition','觀測條件'].includes(name))range.format.columnWidth=46;
   if(name==='metric')range.format.columnWidth=50;
   if(name==='background_transcripts'||name==='n_genetically_affected')range.format.columnWidth=24;
   if(!numeric)s.getRangeByIndexes(start+1,j,rows-1,1).format.wrapText=true;
   if(id==='Full_summary'&&j>=2)range.format.columnWidth=j<5?24:23;
   if(numeric){
     const body=s.getRangeByIndexes(start+1,j,rows-1,1);
     const rate=(id==='Full_summary'&&!name.endsWith('數'))||['mean','estimate','lower','upper','monte_carlo_se','bootstrap_se','qtl_detection_rate',
       'null_detection_rate','target_reliability','mean_realized_reliability'].includes(name)||
       /^(fraction_|sensitivity_|wrong_direction_rate|false_mediation_rate|directional_coverage|direction_accuracy|directional_fdp)/.test(name);
     body.setNumberFormat(rate?'0.0%':'#,##0.000');
     if(!rate&&(/^(repetition|sample_size|background_transcripts|n_|true_|null_qtl_detected|wrong_direction$|false_mediation$|directional_calls$|correct_direction$)/.test(name)||name.endsWith('數')))body.setNumberFormat('#,##0');
     body.format.horizontalAlignment=['background_transcripts','repetition','sample_size'].includes(name)?'center':'right';
   }
 }
 if(rows>30){s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(2);}
 if(id==='Full_summary')s.freezePanes.freezeColumns(2);
 if(id==='Full_summary')s.tabColor='#24496b';
 if(id==='Full_summary'){
   s.getRange('A16:F16').merge();s.getRange('A16').values=[['Worksheet guide']];
   s.getRange('A16:F16').format={font:{name:'Arial',size:12,bold:true},rowHeight:25};
   s.getRange('A18:B18').merge();s.getRange('C18:F18').merge();
   s.getRange('A18').values=[['Worksheet']];s.getRange('C18').values=[['Contents and interpretation']];
   s.getRange('A18:F18').format={fill:'#24496b',font:{name:'Arial',size:10,bold:true,color:'#FFFFFF'},rowHeight:25,verticalAlignment:'center'};
   preferred.forEach((key,index)=>{
     const row=19+index;s.getRange(`A${row}:B${row}`).merge();s.getRange(`C${row}:F${row}`).merge();
     s.getRange(`A${row}`).values=[[names[key]]];s.getRange(`C${row}`).values=[[labels.guide[key]]];
     s.getRange(`A${row}:F${row}`).format={font:{name:'Arial',size:10,color:'#18212c'},wrapText:true,rowHeight:38,verticalAlignment:'center',fill:index%2?'#FFFFFF':'#F0F3F6'};
   });
   s.getRange('A31:F31').merge();
   s.getRange('A31').values=[['L = long noncoding RNA (lncRNA); E = protein-coding gene (PCG); G = genetic variant. Branch A uses an lncRNA cis-QTL anchor; branch B uses a PCG cis-QTL anchor. Sensitivity and wrong-direction rates use all true mediated pairs; pooled accuracy uses directional calls. Unassigned and conflicting outcomes are separate categories. These simulations do not estimate the error rates of the reported TCGA axes.']];
   s.getRange('A31:F31').format={font:{name:'Arial',size:10,color:'#4b5563'},wrapText:true,rowHeight:58,verticalAlignment:'center'};
 }
}
wb.recalculate();
console.log((await wb.inspect({kind:'table',range:"'Full Summary'!A5:F9",include:'values',tableMaxRows:5,tableMaxCols:6,maxChars:2200})).ndjson);
console.log((await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!',options:{useRegex:true,maxResults:10},maxChars:1000})).ndjson);
for(const id of preferred){if(!source[id])continue;
 const blob=await wb.render({sheetName:names[id],range:'A1:H11',scale:1.4,format:'png'});
 await fs.writeFile(path.join(previews,`${id}.png`),new Uint8Array(await blob.arrayBuffer()));
 if(['Full_summary','Full_replicates','QTL_replicates'].includes(id)){
   const cols=source[id].columns.length;
   const tail=await wb.render({sheetName:names[id],range:`${column(Math.max(1,cols-7))}4:${column(cols)}11`,scale:1.4,format:'png'});
   await fs.writeFile(path.join(previews,`${id}_tail.png`),new Uint8Array(await tail.arrayBuffer()));
 }
}
const guidePreview=await wb.render({sheetName:'Full Summary',range:'A16:F31',scale:1.3,format:'png'});
await fs.writeFile(path.join(previews,'worksheet_guide.png'),new Uint8Array(await guidePreview.arrayBuffer()));
const sourceBytes=await fs.readFile(path.join(root,'reproducibility/workbook_data.json'));
await fs.writeFile(path.join(root,'reproducibility/workbook_data_english.json'),JSON.stringify({
 source_sha256:createHash('sha256').update(sourceBytes).digest('hex'),sheets:english,guide:preferred.map(k=>[names[k],labels.guide[k]])
},null,2));
const file=await SpreadsheetFile.exportXlsx(wb);
await file.save(outputPath);
// On this Windows runtime, the native renderer fast-fails (0xC0000409) only
// during automatic process teardown, after all awaited writes have completed.
// Exit explicitly after saving; earlier errors still throw, and the exported
// file is independently checked cell by cell by validate_power_workbook.py.
await new Promise(resolve=>process.stdout.write('Exported native XLSX\n',resolve));
process.exit(0);
function column(n){let out='';while(n){n--;out=String.fromCharCode(65+n%26)+out;n=Math.floor(n/26)}return out;}
