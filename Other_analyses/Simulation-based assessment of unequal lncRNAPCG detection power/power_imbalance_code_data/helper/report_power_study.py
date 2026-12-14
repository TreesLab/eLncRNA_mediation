"""Report only completed paired simulation runs; no inference or parameter tuning."""
from pathlib import Path
import argparse
import hashlib
import html
import json
import zipfile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.ticker import PercentFormatter

CONDITIONS=['equal_reliability','lncRNA_lower_reliability','PCG_lower_reliability']
CASES=['forward','reverse','shared_G_no_mediation']
CN={'equal_reliability':'兩者可靠度相同','lncRNA_lower_reliability':'lncRNA 可靠度較低',
    'PCG_lower_reliability':'PCG 可靠度較低','forward':'真實 L→E','reverse':'真實 E→L',
    'shared_G_no_mediation':'共同遺傳調控、無轉錄本中介'}
EN={'forward':'True L → E','reverse':'True E → L','shared_G_no_mediation':'Shared G, no mediation'}
LABELS=['Equal\n0.9 / 0.9','L lower\n0.5 / 0.9','E lower\n0.9 / 0.5']
METRICS={'sensitivity_correct_direction':'正確方向敏感度','wrong_direction_rate':'方向判反率',
    'false_mediation_rate':'假中介比例','directional_coverage':'方向判定覆蓋率',
    'direction_accuracy':'有方向判定者的正確率','fraction_unassigned':'未判定比例',
    'fraction_conflicting':'最終衝突比例','fraction_branch_A':'A 分支建立比例',
    'fraction_branch_B':'B 分支建立比例','fraction_two_constructed':'雙分支建立比例',
    'fraction_two_pct_consistent':'雙分支均通過 PCT 且一致比例'}

def fmt(x):
    return '不適用／無有效判定' if pd.isna(x) else f'{100*x:.1f}%'

def cell(row):
    return f'{fmt(row["mean"])} [{fmt(row["lower"])}, {fmt(row["upper"])}]'

def table(df):
    return df.to_html(index=False,escape=True,border=0,na_rep='不適用')

def select(df,**where):
    for k,v in where.items(): df=df.loc[df[k].eq(v)]
    if len(df)!=1: raise ValueError(f'Expected one result: {where}, found {len(df)}')
    return df.iloc[0]

def draw(cal,impact,path):
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':12,
        'axes.labelsize':12,'axes.titlesize':12,'xtick.labelsize':10,'ytick.labelsize':10,
        'pdf.fonttype':42,'ps.fonttype':42})
    x=np.arange(3); colors=['#245b91','#b45c27']; figures=[]
    fig,axes=plt.subplots(2,3,figsize=(10.6,6.6),constrained_layout=True)
    for ax,case in zip(axes[0],CASES):
        for offset,kind,color,label in [(-.08,'lncRNA',colors[0],'lncRNA'),(.08,'protein_coding',colors[1],'PCG')]:
            rows=[select(cal,population='candidate',case=case,kind=kind,condition=c,metric='qtl_detection_rate') for c in CONDITIONS]
            y=np.array([r['mean'] for r in rows]); lower=np.array([r['lower'] for r in rows]); upper=np.array([r['upper'] for r in rows])
            ax.errorbar(x+offset,y,yerr=np.vstack([y-lower,upper-y]),fmt='o-',color=color,capsize=3,label=label)
        ax.set_title(EN[case]); ax.set_ylim(-.03,1.03); ax.set_ylabel('cis-QTL detection rate')
        ax.set_xticks(x,LABELS); ax.grid(axis='y',alpha=.2);ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    axes[0,0].legend(frameon=False,fontsize=10,loc='lower left')
    specs=[('sensitivity_correct_direction','Correct-direction sensitivity',CASES[:2]),
           ('wrong_direction_rate','Wrong-direction rate',CASES[:2]),
           ('false_mediation_rate','False mediation / null pairs',[CASES[2]])]
    for ax,(metric,title,cases) in zip(axes[1],specs):
        max_upper=0.
        for j,case in enumerate(cases):
            rows=[select(impact,case=case,method='Full',condition=c,metric=metric) for c in CONDITIONS]
            y=np.array([r['mean'] for r in rows]); lo=np.array([r['lower'] for r in rows]); hi=np.array([r['upper'] for r in rows])
            max_upper=max(max_upper,float(np.nanmax(hi)))
            ax.errorbar(x+(j-.5)*.08,y,yerr=np.vstack([y-lo,hi-y]),fmt='o-',capsize=3,
                color=colors[j],label=EN[case])
        ax.set_title(title); ax.set_ylabel('Proportion'); ax.set_xticks(x,LABELS)
        upper=1.03
        if metric=='wrong_direction_rate':upper=max(.10,np.ceil(max_upper*1.15/.05)*.05)
        if metric=='false_mediation_rate':upper=max(.01,np.ceil(max_upper*1.15/.005)*.005)
        ax.set_ylim(-.025*upper,upper); ax.grid(axis='y',alpha=.2)
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=1 if upper<.2 else 0))
        if len(cases)>1: ax.legend(frameon=False,fontsize=10,loc='best')
    fig.supxlabel('Reliability: lncRNA / PCG. N=350; 100 paired repetitions; 95% CIs. Note different y-axis scales.',fontsize=10)
    fig.savefig(path/'power_impact.png',dpi=300); figures.append(fig)
    fig2,axes=plt.subplots(1,3,figsize=(10.6,3.8),constrained_layout=True)
    for ax,case in zip(axes,CASES):
        bottom=np.zeros(3)
        for metric,label,color in [('fraction_no_branch','No branch','#d4d8dd'),
            ('fraction_one_constructed','One branch','#8da7bf'),('fraction_two_constructed','Two branches','#245b91')]:
            ys=np.array([select(impact,case=case,method='Full',condition=c,metric=metric)['mean'] for c in CONDITIONS])
            ax.bar(x,ys,bottom=bottom,color=color,label=label,width=.65); bottom+=ys
        ax.set_title(EN[case]); ax.set_ylabel('Candidate pairs'); ax.set_ylim(0,1.03); ax.set_xticks(x,LABELS)
        ax.yaxis.set_major_formatter(PercentFormatter(1,decimals=0))
    axes[-1].legend(frameon=False,fontsize=10,loc='upper left',bbox_to_anchor=(1.01,1))
    fig2.supxlabel('Reliability pairs: lncRNA / PCG. Mean across 100 paired repetitions (N=350).',fontsize=10)
    fig2.savefig(path/'branch_support.png',dpi=300); figures.append(fig2)
    with PdfPages(path/'power_imbalance_figures.pdf') as pdf:
        for f in figures: pdf.savefig(f)
    for f in figures: plt.close(f)

def summarize(primary,sensitivity,out):
    out.mkdir(parents=True,exist_ok=True); figdir=out/'figures'; figdir.mkdir(exist_ok=True)
    completed=json.loads((primary/'RUN_COMPLETED.json').read_text())
    if completed['completed_repetitions']!=100: raise RuntimeError('Primary run is not complete')
    validation=json.loads((out/'reproducibility/FINAL_VALIDATION.json').read_text())
    assert validation['pass_all'] and validation['completed_datasets']==330
    assert validation['background_candidate_expression_matrices_verified']['matrix_pairs']==120
    cal=pd.read_csv(primary/'power_calibration.tsv',sep='\t')
    imp=pd.read_csv(primary/'power_impact.tsv',sep='\t')
    delta=pd.read_csv(primary/'paired_differences.tsv',sep='\t')
    raw_impact=pd.read_csv(primary/'power_impact_replicates.tsv',sep='\t')
    pooled=pd.read_csv(primary/'pooled_direction_accuracy.tsv',sep='\t')
    pooled_delta=pd.read_csv(primary/'paired_pooled_direction_accuracy.tsv',sep='\t')
    qdelta=pd.read_csv(primary/'paired_qtl_differences.tsv',sep='\t')
    audit=pd.read_csv(primary/'measurement_audit_replicates.tsv',sep='\t')
    full=imp.loc[imp.method.eq('Full')]
    qrows=[]; irows=[]; drows=[]; qdrows=[]; findings=[]; overview=[]
    for case in CASES:
        for condition in CONDITIONS:
            base={'真實關係':CN[case],'觀測條件':CN[condition]}
            q={**base}; iv={**base}; numeric={**base}
            raw=raw_impact.loc[raw_impact.case.eq(case)&raw_impact.condition.eq(condition)&raw_impact.method.eq('Full')]
            counts={'候選配對數':int(raw.n_candidates.sum()),'方向判定配對數':int(raw.directional_calls.sum()),
                    '方向正確配對數':int(raw.correct_direction.sum())}
            iv.update(counts);numeric.update(counts)
            for kind,label in [('lncRNA','lncRNA QTL 偵測率'),('protein_coding','PCG QTL 偵測率')]:
                r=select(cal,population='candidate',case=case,kind=kind,condition=condition,metric='qtl_detection_rate')
                q[label]=cell(r); numeric[label]=r['mean']
            for metric in ['fraction_branch_A','fraction_branch_B','fraction_two_constructed',
                           'sensitivity_correct_direction','wrong_direction_rate','false_mediation_rate',
                           'directional_coverage','direction_accuracy','fraction_unassigned','fraction_conflicting']:
                r=select(full,case=case,condition=condition,metric=metric)
                if metric=='direction_accuracy':
                    r=select(pooled,case=case,condition=condition)
                    label='方向判定合併正確率'
                    iv[label]=f'{fmt(r["estimate"])} [{fmt(r["lower"])}, {fmt(r["upper"])}]'
                    numeric[label]=r['estimate']
                else:
                    iv[METRICS[metric]]=cell(r); numeric[METRICS[metric]]=r['mean']
            overview.append(numeric); qrows.append(q); irows.append(iv)
        for condition in CONDITIONS[1:]:
            for kind,label in [('lncRNA','lncRNA'),('protein_coding','PCG')]:
                r=select(qdelta,population='candidate',case=case,kind=kind,condition=condition,metric='qtl_detection_rate')
                qdrows.append({'真實關係':CN[case],'降低可靠度條件':CN[condition],
                    'QTL 轉錄本類型':label,'QTL 偵測率差異（百分點）':f'{100*r["mean"]:+.1f}',
                    '95% 配對區間（百分點）':f'[{100*r["lower"]:+.1f}, {100*r["upper"]:+.1f}]'})
            for metric in ['sensitivity_correct_direction','wrong_direction_rate','false_mediation_rate','fraction_two_constructed']:
                r=select(delta,case=case,method='Full',condition=condition,metric=metric)
                if pd.isna(r['mean']): continue
                drows.append({'真實關係':CN[case],'相對於同可靠度組':CN[condition],
                    '指標':METRICS[metric],'配對差異（百分點）':f'{100*r["mean"]:+.1f}',
                    '95% bootstrap 區間（百分點）':f'[{100*r["lower"]:+.1f}, {100*r["upper"]:+.1f}]',
                    '有效配對重複':int(r['n_valid_repetitions'])})
        if case!='shared_G_no_mediation':
            a=select(full,case=case,condition=CONDITIONS[0],metric='sensitivity_correct_direction')
            b=select(full,case=case,condition=CONDITIONS[1],metric='sensitivity_correct_direction')
            c=select(full,case=case,condition=CONDITIONS[2],metric='sensitivity_correct_direction')
            findings.append(f'{CN[case]}：Full 的正確方向敏感度在兩者同可靠度、lncRNA 較低及 PCG 較低三組分別為 {fmt(a["mean"])}、{fmt(b["mean"])}、{fmt(c["mean"])}。')
    for case,condition,label in [('forward',CONDITIONS[1],'上游為 lncRNA'),('reverse',CONDITIONS[2],'上游為 PCG')]:
        wrong=select(full,case=case,condition=condition,metric='wrong_direction_rate')
        accuracy=select(pooled,case=case,condition=condition)
        raw=raw_impact.loc[raw_impact.method.eq('Full')&raw_impact.case.eq(case)&raw_impact.condition.eq(condition)]
        findings.append(f'降低真正上游可靠度（{label}）：判反 {int(raw.wrong_direction.sum())}/{int(raw.n_candidates.sum())}，判反率 {cell(wrong)}；有方向判定者的合併正確率為 {fmt(accuracy["estimate"])}。')
    pd.DataFrame(overview).to_csv(out/'主要結果摘要.csv',index=False,encoding='utf-8-sig')
    draw(cal,imp,figdir)
    nverified=len(list((primary/'archive_index').glob('rep*.json'))) if (primary/'archive_index').exists() else len(list((primary/'runs').glob('rep*/PAIRING_VERIFIED.json')))
    if nverified!=100: raise RuntimeError(f'Only {nverified} verified paired repetitions')
    rel=audit.groupby(['condition','kind'],as_index=False).agg(
        設定可靠度=('target_reliability','mean'),實際變異成分可靠度=('mean_realized_reliability','mean'),
        重複次數=('repetition','nunique'))
    rel['condition']=rel.condition.map(CN)
    accuracy_differences=[]
    for _,r in pooled_delta.iterrows():
        accuracy_differences.append({'真實關係':CN[r['case']],'降低可靠度條件':CN[r['condition']],
            '合併正確率差異（百分點）':'不適用' if pd.isna(r['estimate']) else f'{100*r["estimate"]:+.1f}',
            '95% 配對區間（百分點）':'不適用' if pd.isna(r['lower']) else f'[{100*r["lower"]:+.1f}, {100*r["upper"]:+.1f}]',
            '有效 bootstrap 次數':int(r['n_valid_bootstrap'])})
    sensitivity_text='<p>較大背景敏感度檢查未完成，不以其支持結論。</p>'
    sensitivity_tables=[]
    if sensitivity and (sensitivity/'RUN_COMPLETED.json').exists():
        sim=pd.read_csv(sensitivity/'power_impact.tsv',sep='\t')
        sc=pd.read_csv(sensitivity/'power_calibration.tsv',sep='\t')
        from bench.power_study import summarize_repetitions
        bgraw=pd.read_csv(sensitivity/'power_impact_replicates.tsv',sep='\t').query('method == "Full"')
        paired=bgraw.merge(raw_impact.query('method == "Full" and repetition <= 10'),
            on=['repetition','condition','case'],suffixes=('_5000','_2000'),validate='one_to_one')
        assert len(paired)==90
        bgmetrics=['sensitivity_correct_direction','wrong_direction_rate','false_mediation_rate','fraction_two_constructed']
        bgdiff=paired[['repetition','condition','case']].copy()
        for metric in bgmetrics:bgdiff[metric]=paired[metric+'_5000']-paired[metric+'_2000']
        bgpaired=summarize_repetitions(bgdiff,['case','condition'],bgmetrics)
        assert bgpaired.equals(summarize_repetitions(bgdiff,['case','condition'],bgmetrics))
        bgdiff.to_csv(sensitivity/'background_count_paired_differences_replicates.tsv',sep='\t',index=False,float_format='%.15g')
        bgpaired.to_csv(sensitivity/'background_count_paired_differences.tsv',sep='\t',index=False,float_format='%.15g')
        bgcomparison=[]
        for _,r in bgpaired.iterrows():
            if pd.isna(r['mean']):continue
            if r['metric']=='false_mediation_rate' and r['case']!='shared_G_no_mediation':continue
            bgcomparison.append({'真實關係':CN[r['case']],'量測條件':CN[r['condition']],
                '指標':METRICS[r['metric']],'5,000−2,000 差異（百分點）':f'{100*r["mean"]:+.1f}',
                '95% 配對區間（百分點）':f'[{100*r["lower"]:+.1f}, {100*r["upper"]:+.1f}]'})
        for case in CASES:
            for condition in CONDITIONS:
                row={'真實關係':CN[case],'觀測條件':CN[condition]}
                for metric in ['sensitivity_correct_direction','wrong_direction_rate','false_mediation_rate','fraction_two_constructed']:
                    r=select(sim,case=case,condition=condition,method='Full',metric=metric)
                    row[METRICS[metric]]=cell(r)
                sensitivity_tables.append(row)
        sensitivity_text='<p>補充使用 5,000 個背景轉錄本、10 次配對重複（與主分析第 1–10 次使用相同候選生物訊號與種子）。另外直接讀取已校驗的原始封存，核對三條件下候選轉錄本的真實、觀測、INT 及調整後表現矩陣，共 120 對矩陣、2,520,000 個數值；確認背景數目改變沒有改變候選表現訊號（容許浮點誤差 10⁻¹²）。此處重複數較少，區間較不穩定，應用於背景敏感度判讀，不能取代主分析。</p>'+table(pd.DataFrame(sensitivity_tables))
        sensitivity_text+='<h3>背景數目的實際配對比較</h3><p>以下只比較兩種背景各自相同的第 1–10 次重複，不能直接拿 5,000 背景的 10 次平均減去主分析全部 100 次平均。每次先算 5,000−2,000 的差，再對 10 個重複作 4,000 次 bootstrap。</p>'+table(pd.DataFrame(bgcomparison))
    title='lncRNA 與 PCG 偵測力不平衡的配對模擬分析'
    parts=[f'<!doctype html><html lang="zh-Hant"><meta charset="utf-8"><title>{title}</title>',
        '<style>body{font:16px/1.75 system-ui,"Microsoft JhengHei",sans-serif;color:#202631;max-width:1250px;margin:32px auto;padding:0 24px}h1{font-size:28px}h2{font-size:21px;margin-top:32px}table{border-collapse:collapse;font-size:14px;width:100%;margin:16px 0}td,th{padding:9px 12px;border:1px solid #d9d9d9;vertical-align:top}th{background:#edf1f6;text-align:left}img{width:100%;height:auto}code{background:#f1f3f5;padding:2px 4px}.wide{overflow-x:auto}li{margin:5px 0}</style>',
        f'<h1>{title}</h1><p>完成日期：2026-11-12（Asia/Taipei）。對應 Reviewer 2 Point 4 的 unequal lncRNA/PCG power；主要結果為原始 Full framework。</p>',
        '<h2>分析目的與主要結果</h2><p>固定因果結構與真實表現量，改變兩類轉錄本的觀測可靠度，直接量化其對 QTL、互補分支及最終方向推論的影響。這是模擬敏感度分析，沒有使用實際 TPM 進行 expression matching。</p>',
        '<ul>'+''.join('<li>'+html.escape(t)+'</li>' for t in findings)+'</ul>',
        '<p><strong>主要判讀：本實驗不能支持「lncRNA／PCG power 不平衡沒有影響」的說法。</strong>降低真正上游的量測可靠度時，會增加方向判反；降低真正下游的可靠度時，主要表現為 QTL 與分支漏失、端到端敏感度下降。這是預設誤差模型下觀察到的模式，不能據此聲稱真實 TCGA 中有相同比例的錯誤，也不能說互補分支已消除所有偵測力偏差。</p>',
        '<p>方向正確率必須搭配敏感度與方向判定覆蓋率閱讀。未做出方向判定的配對仍包含在端到端敏感度分母；不能因只留下少數配對，就將較高的條件正確率解讀成整體可靠。</p>',
        '<h2>輸入資料與事先設定</h2>',
        '<p>使用真實 IGSR／1000 Genomes GRCh38 EUR 基因型參考 panel：503 位個體、22 條常染色體上的 24 個預先選定區域、2,400 個 SNP。每次不放回抽取 350 位個體，抽樣後再施行 MAF／HWE 等 SNP 品質篩選。每個資料集含正向中介、反向中介及共同遺傳調控但無轉錄本中介各 10 個候選配對，另加 2,000 個背景轉錄本（25% lncRNA、75% PCG）。各背景轉錄本以 0.5 機率設有直接遺傳效應，其效應變異控制參數均勻抽自 0.02–0.30。</p>',
        '<p>主分析有 100 次獨立生物模擬，每次各產生三種可靠度條件，共 300 個資料集。每種真實拓撲在每個條件下共評估 1,000 個候選配對；這些配對不是被當成 1,000 個獨立模擬單位。</p>',
        '<table><tr><th>條件</th><th>lncRNA 可靠度</th><th>PCG 可靠度</th></tr><tr><td>兩者量測可靠度相同</td><td>0.9</td><td>0.9</td></tr><tr><td>lncRNA 可靠度較低</td><td>0.5</td><td>0.9</td></tr><tr><td>PCG 可靠度較低</td><td>0.9</td><td>0.5</td></tr></table>',
        '<p>相同量測可靠度不代表相同 QTL 偵測力：純中介模型的下游遺傳效應會經中介路徑傳遞，未必等於上游效應。因此下文實際報告兩類轉錄本各自的 QTL 偵測率。</p>',
        '<p>本次固定使用真實參考基因型中 r² 約 0.5（容許 ±0.1）、相距不超過 1 Mb 的兩個錨點，候選轉錄本位置設在各錨點附近。這是局部、連鎖區域內的控制設計，不是跨染色體或遠端 axes 的全基因組抽樣。LD 強度沒有在本次第二部分分析中作完整掃描。</p>',
        '<h2>量測誤差與配對控制</h2>',
        '<p>先求解真實結構方程：正向為 L*=aG+εL+共變數效應、E*=bL*+εE+共變數效應；反向交換中介角色。無中介對照為 G 分別影響 L* 與 E*，兩者無直接轉錄本調控邊。主要設定的直接遺傳變異控制參數為 0.25、中介係數為 0.6。這些是生成方程的參數，不是下游表現量的最終總遺傳率。</p>',
        '<p>再加入獨立 Gaussian 觀測誤差：Lobs=L*+δL，Eobs=E*+δE。對每個轉錄本，以 Var(δ)=Var(X*)×(1−r)/r 設定目標可靠度 r；同一誤差模型也用於背景轉錄本。誤差只加在已完成的結構方程輸出上，絕不經中介方程傳到下游。</p>',
        '<p>三個條件共用個體、SNP、真實表現量、因果方向、生物殘差及共變數，也共用標準常態誤差抽樣，只改變誤差幅度。獨立誤差 RNG 不消耗 SEM 的 RNG。100 次主分析均通過逐檔 SHA-256 配對一致性檢查。</p>',
        table(rel),
        '<p>實際可靠度表為有限樣本中的變異成分比，可能略偏離目標值。可靠度定義在 INT 之前；不宣稱 INT 後仍維持相同數值，也不將 0.5 或 0.9 說成從原研究量測得到。</p>',
        '<h2>原始推論流程</h2>',
        '<p>觀測表現量先作跨個體 inverse-normal transformation，再扣除兩個已測共變數及五個 genotype PCs。QTL／BN／MRPC 使用調整後表現量；原始 PCT 依公開程式使用正規化但未扣除共變數的表現量，並以 R/ppcor 平行驗證。</p>',
        '<p>使用原始 QTLtools 1.3.1：cis 1,000 次排列、Storey/qvalue 程序及逐轉錄本名義門檻；trans 為 100 個固定種子的完整表現矩陣排列，保留原始 FDR 估計、Stouffer 合併與停止規則。QTL 門檻為 0.05；PCT 要求兩個轉錄本未控制 QTL 的相關 P 值、以及控制 QTL 的偏相關 P 值都小於 0.05。BN 使用作者原始 bnlearn 4.9 BGe 程式。Full 保留單一通過分支或雙分支一致者，排除兩個 PCT-passing 分支的衝突。</p>',
        '<p>背景轉錄本參與完整 QTL 檢定及校正。只在 QTL 與 lead-trio 建立後，將逐 trio 推論限制於事先指定候選配對；此步驟已以端到端測試確認候選配對輸出與完整推論完全一致。推論不讀取 ground truth，只有評分使用真值。</p>',
        '<p>A 分支以 lncRNA 的 cis-eQTL 為遺傳錨點，連結該 SNP 對 PCG 的 trans 關聯；B 分支交換兩種轉錄本的 cis／trans 角色。「分支建立」表示已經通過 QTL 篩選而建立 lead-SNP trio，尚不代表通過 PCT 或做出正確方向判定。雙分支建立比例與雙分支都通過 PCT 且一致的比例另行保留。</p>',
        '<p>cis 搜尋視窗為 1 Mb；後續目標轉錄本掃描保留公開程式的 QTLtools trans --window 1 設定（1 bp），因此程式命名的 trans 結果可以包含鄰近基因，不能將此處所有 trans 命中都解讀為距離超過 1 Mb 的遠端作用。參數定義見 <a href="https://qtltools.github.io/qtltools/pages/QTLtools-trans.1.html">QTLtools 官方 trans 文件</a>；原始命令見程式包內 vendor/eLncRNA_mediation/03_eQTLs_prediction/eQTLs_prediction.smk。</p>',
        '<h2>實際 QTL 偵測力</h2><p>候選配對三種拓撲的兩個轉錄本都具有真正直接或經中介傳遞的遺傳效應。偵測率以轉錄本是否有至少一個顯著 cis-QTL 計算，分母包含所有這些候選轉錄本，不排除未通過 QTL 者；這不是要求選中真正 causal SNP 的比例。lead SNP 與 causal SNP 的 LD 另保存在原始結果的 causal_lead_ld.tsv。</p>',
        table(pd.DataFrame(qrows)),
        '<h3>QTL 偵測率的配對差異</h3><p>每次比較相同生物資料的兩個條件，再以重複為單位 bootstrap 4,000 次；差異為降低可靠度組減去同可靠度組。另一類轉錄本的觀測值與 cis-QTL 結果固定，是本實驗的配對控制。</p>',
        table(pd.DataFrame(qdrows)),
        '<h2>對最終 Full framework 的影響</h2><p>方向判定合併正確率＝該組所有重複的正確方向判定總數／方向性判定總數；其 95% 區間以生物模擬重複為叢集進行 bootstrap。其餘比例列出逐次評估的平均與 95% percentile bootstrap 區間：敏感度＝正確方向判定／所有真實中介配對；判反率＝錯誤方向判定／所有真實中介配對；假中介比例＝對無中介配對做出方向性中介判定的數量／該情境全部候選配對（在無中介對照組，即為所有無中介配對）。未判定比例只計 unassigned；獨立模型與衝突是另外的分類，方向判定覆蓋率才表示實際輸出方向的比例。</p>',
        '<div class="wide">'+table(pd.DataFrame(irows))+'</div>',
        '<img src="figures/power_impact.png" alt="QTL detection and Full direction outcomes">',
        '<img src="figures/branch_support.png" alt="Availability of complementary branches">',
        '<h2>同次模擬的配對差異</h2><p>每次先計算「降低可靠度組 − 同可靠度組」，再對 100 個配對重複作 4,000 次 bootstrap。數值為百分點，不是相對百分比。區間涵蓋零時不宣稱已建立明確差異。</p>',
        table(pd.DataFrame(drows)),
        '<h3>合併方向正確率的配對差異</h3><p>合併正確率以全部方向判定數加權，與逐次條件正確率的平均不同。每次 bootstrap 對兩個條件使用相同的重複編號抽樣，再比較兩組正確判定總數／方向判定總數的差異；沒有方向判定的重複仍以其零筆判定包含在抽樣中。若抽樣後任一組分母為零，該次差異列為不適用。</p>',
        table(pd.DataFrame(accuracy_differences)),
        '<h2>較大檢定背景的敏感度檢查</h2>',sensitivity_text,
        '<h2>統計不確定性與限制</h2><ul>',
        '<li>bootstrap 與 Monte Carlo SE 的單位是獨立生物模擬重複。每次 QTL 的 100 次 trans 排列不是生物模擬重複，候選配對也不是獨立的重複單位。</li>',
        '<li>所列為逐項描述性 95% 區間，沒有作多重比較校正，不應用來宣稱所有情境的全域統計顯著性。</li>',
        '<li>無方向性判定時，逐次 direction accuracy／directional FDP 為不適用，沒有填成有利的零；原始表保留有效與總重複次數。原始逐次指標的平均值是有判定重複中的條件平均；主表另用方向判定總數加權的合併正確率，兩者可能不同。</li>',
        '<li>全零事件的非參數 bootstrap 區間會退化，不能據此宣稱真實錯誤率恆為零。QTL 的名義 FDR 門檻不等於最終 axes 的全域 FDR 保證。</li>',
        '<li>這是給定真實基因型 panel、預設因果情境混合及觀測誤差模型的控制實驗。沒有從 TPM、read counts 或技術重複估計量測誤差，也沒有完整模擬 RNA-seq 零值、TMM、PEER 重估或讀段歧義。</li>',
        '<li>所有候選配對使用局部連鎖錨點；不能據此將結果推廣到所有基因距離、LD 強度或跨染色體情境。原始 trans --window 1 的意義與論文最終 distant-axis 篩選若不同，仍須在真實資料或另一個幾何設計下另外確認。</li>',
        '<li>本分析處理 Point 4 第二部分，不能代替真實 axes／tiers 的門檻敏感度，也不是 LD、pleiotropy、confounding 的完整第三部分 benchmark。模擬方向正確率不等於論文 628 個 effect-sign-consistent axes 的方向驗證。</li></ul>',
        '<h2>檔案與重現</h2><p>主要結果摘要.csv 為精簡數值總表；完整數值、有效重複數、Monte Carlo SE、配對差異與逐次結果位於 primary/ 下的同名 TSV。原始每次輸入、QTL、BN、PCT、MRPC、命令與檢查點完整保存在 primary/archives/ 的逐重複 tar.zst 檔。每個封存檔都已解壓逐檔比對 SHA-256，確認原始 bytes 完全一致後才清除 Linux 暫存副本；驗證索引在 archive_index/。背景敏感度位於 background_sensitivity/，格式相同。runs/ 若仍存在，僅為轉換執行方式前保留的初期中間檔，正式完整結果以 archives/ 為準。STUDY_DESIGN.json 與各 STUDY_PLAN.json 記錄事前設定，reproducibility/ 保存版本、測試與來源。</p>',
        '<p>power_imbalance_results.xlsx 將主要數值整理為 11 個工作表，是方便閱讀的結果快照；不需逐一開啟原始封存檔。figures/power_imbalance_figures.pdf 是兩頁向量圖。reproducibility/power_study_code_and_reference.zip 包含可重跑程式、鎖定環境、作者原始程式及實際使用的公開參考 panel；重現操作見同目錄的「重現說明.txt」。FINAL_VALIDATION.json 記錄最終驗證，deliverables_sha256.json 供核對交付檔案。</p>',
        '<p>resource_benchmark/ 僅保存 Windows 掛載與 Linux 暫存的 I/O 效能比較及一致性檢查，不是額外生物模擬，也不計入任何統計分母。reproducibility/XLSX_VALIDATION.json 記錄 Excel 逐格核對；DELIVERY_QA.json 記錄原始流程測試、PDF 及工作表視覺檢查。一般閱讀只需要 HTML、Excel 與 PDF 三個檔案。</p>',
        '<p>公開來源：<a href="https://github.com/TreesLab/eLncRNA_mediation">作者原始分析程式</a>；<a href="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/">IGSR 真實基因型</a>。實際下載區域與檔案雜湊另見參考 panel 的 provenance。</p></html>']
    (out/'分析詳細說明.html').write_text('\n'.join(parts),encoding='utf-8')
    # Typed numeric source for the native Excel reporting workbook.
    sheets={
        'Full_summary':pd.DataFrame(overview),
        'Full_statistics':full,
        'Pooled_accuracy':pooled,
        'Pooled_accuracy_differences':pooled_delta,
        'QTL_power':cal,
        'QTL_paired_differences':qdelta,
        'QTL_replicates':pd.read_csv(primary/'power_calibration_replicates.tsv',sep='\t'),
        'Full_paired_differences':delta.loc[delta.method.eq('Full')],
        'Full_replicates':raw_impact.query('method == "Full"'),
        'Measurement_audit':audit,
    }
    if sensitivity_tables: sheets['Background_sensitivity']=bgpaired
    payload={name:dict(columns=list(df.columns),rows=json.loads(df.to_json(orient='values',force_ascii=False,double_precision=15))) for name,df in sheets.items()}
    (out/'reproducibility').mkdir(exist_ok=True)
    (out/'reproducibility/workbook_data.json').write_text(json.dumps(payload,ensure_ascii=False,allow_nan=False),encoding='utf-8')
    readme='''先開「分析詳細說明.html」閱讀方法、結果、圖表與限制。
power_imbalance_results.xlsx：11 個工作表的完整數值報表；比例與次數保留數值型態。
主要結果摘要.csv：原始 Full framework 的精簡數值。
figures/power_imbalance_figures.pdf：兩頁可縮放圖；另附 PNG 預覽。
primary/：100 次配對重複、三種可靠度，共 300 個資料集；完整中間檔在 archives/，逐檔校驗在 archive_index/。
background_sensitivity/：5,000 背景轉錄本、10 次配對重複的補充檢查。
calibration/：正式執行前的校準；與正式第 1 次重複相同種子，不重複算成額外證據。
resource_benchmark/：儲存位置的 I/O 效能與一致性檢查，不是統計分析結果。
STUDY_DESIGN.json：事前設定。reproducibility/：程式、環境、測試及重現資訊。
本分析只對應 Reviewer 2 Point 4 的第二部分，不代表整題已完成。
'''
    (out/'先讀我.txt').write_text(readme,encoding='utf-8-sig')
    print(json.dumps(dict(primary=completed,paired_verified=nverified,report=str(out/'分析詳細說明.html')),ensure_ascii=False))

if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--root',required=True); a=p.parse_args()
    root=Path(a.root); summarize(root/'primary',root/'background_sensitivity',root)
