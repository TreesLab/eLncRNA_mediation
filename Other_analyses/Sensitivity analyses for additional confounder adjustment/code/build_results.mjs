import fs from 'node:fs/promises';
import path from 'node:path';
import {Workbook,SpreadsheetFile} from '@oai/artifact-tool';
const root=path.resolve(import.meta.dirname,'..');
const data=JSON.parse(await fs.readFile(path.join(root,'workbook_data.json'),'utf8'));
const wb=Workbook.create();
for(const n of ['Summary','Tissues','Axes','Branches','Tiers','COLCA1','Methods'])wb.worksheets.add(n);
const col=n=>{let s='';for(;n;n=Math.floor((n-1)/26))s=String.fromCharCode(65+(n-1)%26)+s;return s;};
const font='Helvetica Neue';
function sheet(name,title,obj,options={}){
 const s=wb.worksheets.getItem(name),nc=obj.columns.length,nr=obj.data.length,last=nr+5,end=col(nc+1);
 s.showGridLines=false;
 s.getRange(`B2:${end}${last}`).format.font={name:font,size:10,color:'#202020'};
 s.getRange(`B2:${end}${last}`).format.verticalAlignment='center';
 s.getRange(`B5:${end}${last}`).format.rowHeight=14;
 s.getRange(`A1:A${last}`).format.columnWidth=2.83203125;
 s.getRange('A2').values=[['x']];s.getRange('A2').format.font={name:font,size:10,color:'#D0D0D0'};
 s.getRange('B2').values=[[title]];s.getRange('B2').format.font={name:font,size:14,bold:true,color:'#233B50'};
 s.getRange(`B2:${end}2`).format.borders={bottom:{style:'thin',color:'#B7C6D0'}};
 s.getRange('B3').values=[[name]];
 for(let c=0;c<nc;c++){
  const label=obj.columns[c];
  let width=options.widths?.[c]??(['tissue','key'].includes(label)?48:/(^L$|^E$|gene|SNP)/i.test(label)?29:label.includes('retention_status')?30:label.includes('reason')?48:label.includes('symbol')?24:24);
  s.getRange(`${col(c+2)}2:${col(c+2)}${last}`).format.columnWidth=width;
 }
 s.getRangeByIndexes(4,1,1,nc).values=[obj.columns.map(c=>c.replaceAll('_',' '))];
 s.getRange(`B5:${end}5`).format={fill:'#F2F2F2',font:{name:font,size:10,bold:true,color:'#233B50'},wrapText:true,horizontalAlignment:'center',verticalAlignment:'center',rowHeight:42};
 for(let start=0;start<nr;start+=2000)s.getRangeByIndexes(start+5,1,Math.min(2000,nr-start),nc).values=obj.data.slice(start,start+2000);
 for(let c=0;c<nc;c++){
  const vs=obj.data.map(r=>r[c]).filter(v=>v!==null);
  if(vs.length&&vs.every(v=>typeof v==='number')){
   const rg=s.getRange(`${col(c+2)}6:${col(c+2)}${last}`);rg.format.horizontalAlignment='right';
   const name=obj.columns[c];rg.setNumberFormat(name==='P'||name==='BH_q'||name==='p'||name==='partial_p'?'0.000000E+00':name.includes('rho')||name.includes('posterior')||name.includes('bge')||['beta','CI_lower','CI_upper','cis_QTL_r'].includes(name)?'0.000000':name==='retention_rate'?'0.00%':'#,##0');
  }
 }
 if(options.rate){
  const [rate,num,den]=options.rate;
  for(let i=0;i<nr;i++)s.getRange(`${col(rate+2)}${i+6}`).formulas=[[`=IFERROR(${col(num+2)}${i+6}/${col(den+2)}${i+6},"n.a.")`]];
  s.getRange(`${col(rate+2)}6:${col(rate+2)}${last}`).setNumberFormat('0.00%');
  s.getRange(`${col(rate+2)}6:${col(rate+2)}${last}`).format.horizontalAlignment='right';
 }
 if(nr>20){s.freezePanes.freezeRows(5);s.freezePanes.freezeColumns(name==='Axes'?4:3);}
 return s;
}
sheet('Tissues','Final confounder sensitivity results by dataset and tissue',data.Tissues,{widths:[40,12,12,...Array(11).fill(23)],rate:[8,7,5]});
sheet('Axes','All 6,664 original axes with final classifications',data.Axes);
sheet('Branches','Final BN and PCT results for every assessed branch and model',data.Branches,{widths:[18,40,12,12,16,24,...Array(11).fill(24)]});
sheet('Tiers','Final retention of fixed cancer evidence classifications',data.Tiers,{widths:[18,12,28,15,...Array(6).fill(24)],rate:[8,7,6]});
sheet('COLCA1','COLCA1 conditional regression results',data.COLCA1,{widths:[18,26,29,20,32,48,18,16,...Array(6).fill(24)]});
const summaryColumns=['Dataset','Model','Baseline','Original axes','Evaluable axes','Baseline L-to-E','Adjusted L-to-E','Retained axes','Retention'];
const summaryObjects=data.Summary.data.map(row=>Object.fromEntries(data.Summary.columns.map((c,i)=>[c,row[i]])));
const order={TCGA:0,GTEx:1,Combined:2};summaryObjects.sort((a,b)=>order[a.group]-order[b.group]||a.model.localeCompare(b.model));
const s=sheet('Summary','Final confounder sensitivity results after BRCA Age correction',{columns:summaryColumns,data:summaryObjects.map(r=>[r.group,r.model,r.baseline,r.original_axes,r.assessable_axes,r.baseline_L_to_E,r.adjusted_L_to_E,r.retained_L_to_E,r.retention_rate])},{widths:[18,12,12,20,22,22,22,22,18]});
const tidx=(group,model)=>data.Tissues.data.findIndex(r=>r[0]===group&&r[1]===model)+6;
for(let i=0;i<summaryObjects.length;i++){
 const r=summaryObjects[i],row=i+6;
 if(r.group!=='Combined'){
  const tr=tidx(r.group,r.model);if(tr<6)throw Error('Missing tissue source');
  for(let c=5;c<=10;c++)s.getRange(`${col(c)}${row}`).formulas=[[`=Tissues!${col(c)}${tr}`]];
 }else{
  const tcga=tidx('TCGA','M2'),gtex=tidx('GTEx','M1');
  for(let c=5;c<=9;c++)s.getRange(`${col(c)}${row}`).formulas=[[`=SUM(Tissues!${col(c)}${tcga},Tissues!${col(c)}${gtex})`]];
  s.getRange(`J${row}`).formulas=[[`=IFERROR(I${row}/G${row},"n.a.")`]];
 }
}
s.getRange('J6:J10').setNumberFormat('0.00%');
const methods=[
 ['Version','Final results incorporate only the BRCA continuous-Age correction. Other 15 TCGA cancers, all 32 GTEx tissues and COLCA1 results are unchanged.','infer.py; audit/verification.json'],
 ['Worksheets','Summary: main dataset results. Tissues: 84 dataset/tissue/model summaries. Axes: all 6,664 original axes. Branches: 19,176 assessed branch/model records. Tiers: 55 disease/evidence strata. COLCA1: 40 conditional regression coefficients.','results/'],
 ['Expression','Supplied unadjusted TPM, gene-wise average-rank inverse-normal transformation over the original covariate-matched cohort, then pair-specific covariate residualization. No TMM was rerun.','infer.py::intnorm, residual, run'],
 ['Reconstructed baseline','This TPM-based M0 does not exactly reproduce the original count/TMM-based expression input. Retention is conditional on the paired-evaluable reconstructed baseline.','infer.py; summarize.py'],
 ['BRCA Age','Age is continuous numeric. One missing-Age sample is excluded by the existing finite-design complete-case mask after INT. INT still uses the same original 987-person cohort.','infer.py::design; audit/age_encoding_audit.json'],
 ['Other original covariates','All supplied PCs, PEER/inferred factors and clinical/technical covariates retain the previous encoding. Numeric columns require all entries numeric, except the explicitly continuous BRCA Age column. Other categorical columns retain reference-level dummy coding.','infer.py::design'],
 ['M0','Original covariates including the intercept, on the complete-case main comparison samples.','infer.py::run'],
 ['TCGA M1','M0 plus ABSOLUTE purity and ESTIMATE ImmuneScore and StromalScore. CIBERSORT fractions and methylation leukocyte scores were not additional primary-model covariates.','infer.py::run; prepare.py::composition'],
 ['TCGA M2','M1 plus log2(1 + Modal_Total_CN) at both the lncRNA and PCG TSS, included jointly in both expression regressions. Main-model matching already requires both CNA values in M0/M1.','infer.py::run; cna.py'],
 ['M0s and M3','Subtype-complete sample subset. M0s refits original covariates; M3 adds composition, both local CNA values and observed mRNA subtype dummies. Nine TCGA cancers have evaluable M3 axes.','infer.py::run'],
 ['GTEx M1','Original covariates plus the supplied tissue-specific deconvolution estimates from Data4_17.zip. Coverage is 17 of 32 study tissues. M2/M0s/M3 are not applicable.','prepare.py::composition; infer.py::run'],
 ['Sample and QC rules','Per-axis complete cases include expression, encoded covariates, added confounders, all constructed SNP anchors and both TCGA CNA values. N >= 100, N - covariate rank >= 30; required genotype/expression variation checks unchanged. Subtype analysis requires at least two groups with at least five samples each.','infer.py::run'],
 ['Collinearity','Scaled, pivoted QR with the original numerical rank threshold. Expression is residualized against its model-specific covariate basis.','infer.py::basis, residual'],
 ['BN','bnlearn 5.2.1 BGe, equal prior model probabilities, iss.mu=1, iss.w=5, nu=sample means. Standardized genotype with residualized expression. Maximum posterior selects one of the same three topologies; no posterior cutoff.','score_bn.R; infer.py::run'],
 ['Branch definitions','A = lncQTL_eLncRNA_eGene; B = eQTL_eGene_eLncRNA. Model m1 is SNP to cis transcript to trans transcript; m2 reverses the transcript order; m3 is shared genetic regulation.','score_bn.R; summarize.py::combine'],
 ['PCT','Spearman correlation of covariate-residualized expressions, before and after ranked-SNP adjustment. Both two-sided nominal P values must be <0.05. Approximate df: N - rank(C) - 1 and N - rank(C) - 2. No new BH criterion replaces the nominal PCT filter.','infer.py::pcor'],
 ['Complementary trios','Every originally constructed branch must have evaluable results. One PCT-passing branch supplies its mapped label; two passing branches must agree. No passing branch is no_PCT_passing_branch, and disagreement is conflict.','summarize.py::combine'],
 ['Retention','M1/M2 compare against M0, M3 against M0s. Denominator: baseline L-to-E axes evaluable in both models. Numerator: their intersection with adjusted L-to-E axes. Adjusted total includes recovered axes and differs from retained intersection.','summarize.py::main'],
 ['Axes status fields','not_evaluated: either comparison model is unassessable. baseline_not_reproduced: evaluable baseline is not L_to_E. not_retained: baseline L_to_E changes in the adjusted model. not_applicable: model is outside the dataset scope. Missing sample sizes remain blank.','code/prepare_report.py'],
 ['Combined Final','TCGA M2 plus GTEx M1, compared with M0. This main summary counts tissue-specific regulatory axes. M3 is reported separately.','summarize.py::main'],
 ['Disease aggregation','Tiers deduplicates fixed original annotations by lncRNA, PCG and cancer context. At least one same tissue-specific axis must be both baseline- and adjusted-supported. Strata use the highest original qualifying tier. No GWAS or clinical association was re-estimated.','summarize.py::main'],
 ['Direction-consistent subset','Retained axes additionally require the adjusted pre-SNP expression-correlation sign to match the original annotation. Original supplied disease totals are 1,750 cancer-associated and 641 direction-consistent units.','summarize.py::main'],
 ['COLCA1 models','GTEx transverse colon, eight targets, the same 264 complete samples. Original_covariates_and_SNP includes COLCA1, all original covariates and chr11_111302186_G_C. Plus_cell_composition adds five cell estimates. Joint_competing_mediators additionally includes POU2AF2 and POU2AF3.','colca.py::main'],
 ['COLCA1 cell covariates','Brush_cell_of_epithelium_proper_of_large_intestine, enterocyte_of_epithelium_of_large_intestine, enteroendocrine_cell, epithelial_cell_of_large_intestine, large_intestine_goblet_cell (each has the input prefix cell_).','colca.py; GTEx Data7 inputs'],
 ['COLCA1 inference','INT expression is standardized in the 264-person common sample set before control residualization. HC3 uses full-model leverage from covariate and residual-predictor projections. Confidence intervals and P values use full-model residual df. BH families contain 8, 8 and 24 coefficients. COLCA1 results were not rerun in the Age correction.','colca.py::bh, main'],
 ['Precision','TSV outputs retain full stored precision. Excel values use native numeric precision; displayed decimal places do not redefine statistical thresholds. No missing statistical result was replaced with zero.','results/'],
 ['Original workflow caveat','Saved original Snakemake PCT inputs use normalized.adjusted expression. Do not describe the original PCT as pre-covariate regression. Exact original real-data execution provenance remains incomplete.','Original source audit'],
 ['Code','The code archive contains corrected analysis code, final raw results, execution instructions, pinned Python requirements and verification records. Individual-level expression/genotype inputs are not embedded in the public-facing code archive.','README.txt']
];
const m=sheet('Methods','Definitions and implementation notes',{columns:['Item','Definition','Code or source'],data:methods},{widths:[29,120,52]});
m.getRange(`B6:D${methods.length+5}`).format.wrapText=true;m.getRange(`B6:D${methods.length+5}`).format.autofitRows();
wb.recalculate();
console.log((await wb.inspect({kind:'table',range:'Summary!B5:J10',tableMaxRows:6,tableMaxCols:9,maxChars:1900})).ndjson);
await fs.mkdir(path.join(root,'deliverables'),{recursive:true});
await(await SpreadsheetFile.exportXlsx(wb)).save(path.join(root,'deliverables/confound_results_final.xlsx'));
await fs.mkdir(path.join(root,'previews'),{recursive:true});
for(const [name,range] of [['Summary','B2:J10'],['Tissues','B2:O12'],['Axes','B2:L11'],['Branches','B2:L11'],['Tiers','B2:K12'],['COLCA1','B2:O11'],['Methods','B2:D12']]){
 const p=await wb.render({sheetName:name,range,scale:1,format:'png'});
 await fs.writeFile(path.join(root,'previews',name+'.png'),new Uint8Array(await p.arrayBuffer()));
}
console.log('FINAL_RESULTS_EXPORTED');
