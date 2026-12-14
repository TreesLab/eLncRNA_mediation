import fs from 'node:fs/promises';
import path from 'node:path';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';

const outputRoot=process.argv[2];
const supportRoot=process.argv[3]||path.dirname(new URL(import.meta.url).pathname);
if(!outputRoot)throw new Error('Usage: node build_workbook.mjs OUTPUT_ROOT SUPPORT_ROOT');
await fs.mkdir(supportRoot,{recursive:true});
const payload=JSON.parse(await fs.readFile(path.join(outputRoot,'results/workbook_payload.json'),'utf8'));
const wb=Workbook.create();
const letter=n=>{let s='';for(;n;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
const expected=[];
for(const spec of payload.sheets){
  const sh=wb.worksheets.add(spec.name);sh.showGridLines=false;
  const lastRow=Math.max(...spec.blocks.map(b=>b.row+b.table.length-1));
  const lastCol=Math.max(...spec.blocks.map(b=>b.table[0].length));
  const used=sh.getRange(`A1:${letter(lastCol)}${lastRow}`);
  used.format.font={name:'Arial',size:10,color:'#202A35'};
  used.format.rowHeight=21;used.format.verticalAlignment='center';
  used.format.columnWidth=22;
  sh.getRange('A2').values=[[spec.title]];
  sh.getRange('A2').format.font={name:'Arial',size:14,bold:true,color:'#17365D'};
  sh.getRange(`A3:${letter(Math.min(lastCol,9))}3`).format.borders={bottom:{style:'thin',color:'#9CAFC4'}};
  sh.getRange('A4').values=[[spec.subtitle]];
  sh.getRange('A4').format.font={name:'Arial',size:10,italic:true,color:'#526174'};
  if(spec.note){sh.getRange('A5').values=[[spec.note]];sh.getRange('A5').format.font={name:'Arial',size:10,color:'#526174'};}
  for(let blockIndex=0;blockIndex<spec.blocks.length;blockIndex++){
    const b=spec.blocks[blockIndex],cols=b.table[0].length,end=b.row+b.table.length-1;
    const address=`A${b.row}:${letter(cols)}${end}`;
    sh.getRange(address).values=b.table;
    const head=sh.getRange(`A${b.row}:${letter(cols)}${b.row}`);
    head.format={fill:'#24466A',font:{name:'Arial',size:10,bold:true,color:'#FFFFFF'},
      rowHeight:48,wrapText:true,horizontalAlignment:'center',verticalAlignment:'center',
      borders:{insideVertical:{style:'thin',color:'#FFFFFF'}}};
    if(b.kind==='summary'){
      sh.getRange(`A${b.row+1}:B${end}`).format.horizontalAlignment='left';
      sh.getRange(`C${b.row+1}:D${end}`).setNumberFormat('#,##0');
      sh.getRange(`E${b.row+1}:I${end}`).setNumberFormat('0.00%');
      sh.getRange(`C${b.row+1}:I${end}`).format.horizontalAlignment='right';
      sh.getRange('A:A').format.columnWidth=30;
      sh.getRange('B:B').format.columnWidth=21;
      sh.getRange('C:D').format.columnWidth=15;
      sh.getRange('E:I').format.columnWidth=22;
      for(let i=1;i<b.table.length;i++){
        if(i%5===1){
          sh.getRange(`A${b.row+i}:I${b.row+i}`).format.borders={top:{style:'thin',color:'#A9BACB'}};
        }
        if(Math.floor((i-1)/5)%2===1)sh.getRange(`A${b.row+i}:I${b.row+i}`).format.fill='#F0F4F8';
      }
    }else if(['guide','definitions','findings'].includes(b.kind)){
      head.format.fill='#E3EAF2';head.format.font={name:'Arial',size:10,bold:true,color:'#24466A'};
      head.format.rowHeight=25;
      sh.getRange(`A${b.row+1}:B${end}`).format.wrapText=false;
      sh.getRange(`A${b.row+1}:B${end}`).format.rowHeight=23;
    }else if(b.kind==='design'){
      sh.getRange('A:A').format.columnWidth=33;
      sh.getRange('B:B').format.columnWidth=135;
      sh.getRange(`A${b.row+1}:B${end}`).format.wrapText=true;
      sh.getRange(`A${b.row+1}:B${end}`).format.rowHeight=43;
      sh.getRange(`A${b.row+1}:A${end}`).format.font={name:'Arial',size:10,bold:true,color:'#24466A'};
    }else{
      const table=sh.tables.add(address,true,`Results${expected.length+1}`);
      table.style='TableStyleMedium2';
      sh.getRange(`A${b.row+1}:${letter(cols)}${end}`).format.rowHeight=20;
      for(let j=0;j<cols;j++){
        const label=b.table[0][j],col=letter(j+1),values=sh.getRange(`${col}${b.row+1}:${col}${end}`);
        const numeric=b.table.slice(1).some(r=>typeof r[j]==='number');
        if(numeric){
          values.format.horizontalAlignment='right';
          const count=label.startsWith('n_')||label==='repetition'||label.startsWith('Replicates')||label==='Total replicates'||label==='Defined bootstrap resamples'||label==='n_tested'||label==='n_detected';
          values.setNumberFormat(count?'#,##0':label.includes('ld_r2')?'0.000':'0.00%');
        }
        if(label==='Estimand')sh.getRange(`${col}:${col}`).format.columnWidth=65;
        if(label==='case'||label==='Scenario or condition')sh.getRange(`${col}:${col}`).format.columnWidth=31;
        if(label==='Metric')sh.getRange(`${col}:${col}`).format.columnWidth=30;
        if(b.kind==='replicates'&&label.length>20)sh.getRange(`${col}:${col}`).format.columnWidth=label.length+3;
      }
      head.format.rowHeight=b.kind==='replicates'?64:52;
    }
    expected.push({sheet:spec.name,range:address,values:b.table});
  }
  if(spec.name==='Summary')sh.tabColor='#24466A';
  if(spec.name==='Study Design')sh.tabColor='#9BAFC4';
  if(lastRow>55)sh.freezePanes.freezeRows(6);
  if(spec.name==='Replicate Results')sh.freezePanes.freezeColumns(4);
  if(spec.name==='Statistics and CIs'||spec.name==='QTL Detection')sh.freezePanes.freezeColumns(2);
}
wb.recalculate();
const inspection=await wb.inspect({kind:'table',range:'Summary!A6:I11',include:'values,formulas',maxChars:5000,tableMaxRows:6,tableMaxCols:9});
await fs.writeFile(path.join(supportRoot,'inspection.ndjson'),inspection.ndjson);
const errors=await wb.inspect({kind:'match',searchTerm:'#REF!|#DIV/0!|#VALUE!|#NAME\\?|#N/A|#NUM!|#NULL!|#SPILL!|#CALC!',options:{useRegex:true,maxResults:100},maxChars:3000});
await fs.writeFile(path.join(supportRoot,'formula_error_scan.ndjson'),errors.ndjson);
const output=await SpreadsheetFile.exportXlsx(wb);
await output.save(path.join(outputRoot,'method_benchmark_results.xlsx'));
await fs.writeFile(path.join(supportRoot,'expected_cells.json'),JSON.stringify(expected));
console.log(JSON.stringify({exported:true,sheets:payload.sheets.length}));
if(process.env.SKIP_PREVIEWS!=='1'){
  const views=[['Summary','A1:I31'],['Summary','A33:I60'],['Scenario Results','A1:I14'],
    ['Statistics and CIs','A1:H13'],['Statistics and CIs','I6:N13'],
    ['Replicate Results','A1:H12'],['Replicate Results','I6:Q12'],['Replicate Results','R6:AC12'],
    ['QTL Detection','A1:K13'],['Study Design','A1:B14'],['Study Design','A36:B60']];
  for(let i=0;i<views.length;i++){
    const [sheetName,range]=views[i];
    if(process.env.PREVIEW_SHEET&&sheetName!==process.env.PREVIEW_SHEET)continue;
    const blob=await wb.render({sheetName,range,scale:1.25,format:'png'});
    await fs.writeFile(path.join(supportRoot,`preview_${i+1}.png`),new Uint8Array(await blob.arrayBuffer()));
    console.log(JSON.stringify({rendered:sheetName,range}));
  }
}
console.log('WORKBOOK_BUILD_COMPLETE');
process.exit(0);
