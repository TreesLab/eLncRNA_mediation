from pathlib import Path
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

def draw(summary,out):
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    major=['Association','BN','BN_PCT','Full','MRPC']
    colors=dict(zip(major,['#777777','#0072B2','#E69F00','#009E73','#CC79A7']))
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
    def save(fig,name):
        fig.savefig(out/f'{name}.png',dpi=300,bbox_inches='tight')
        fig.savefig(out/f'{name}.pdf',bbox_inches='tight'); plt.close(fig)
    # Never manufacture empty panels or replace undefined metrics with zero.
    def panel(metric,name,stratum,case_filter=None):
        d=summary.loc[(summary.metric==metric)&(summary.stratum==stratum)&
                      (summary.analysis=='end_to_end')&summary.method.isin(major)]
        if case_filter: d=d.loc[d.stratum_value.str.contains(case_filter,regex=True)]
        settings=list(d.groupby(['setting_id','sample_size','qtl_alpha','pct_alpha'],sort=True))
        if not settings: return
        fig,axes=plt.subplots(math.ceil(len(settings)/2),2,figsize=(12,4*math.ceil(len(settings)/2)),squeeze=False)
        for ax,(key,part) in zip(axes.flat,settings):
            labels=sorted(part.stratum_value.unique())
            for j,method in enumerate(major):
                vals=part.loc[part.method.eq(method)].set_index('stratum_value').reindex(labels)
                if not vals['mean'].notna().any(): continue
                x=np.arange(len(labels))+(j-2)*.11; mean=vals['mean'].to_numpy()
                line=ax.plot(x,mean,'o',label=method,markersize=4,color=colors[method])[0]
                lo=vals['lower'].to_numpy(); hi=vals['upper'].to_numpy(); good=np.isfinite(lo)&np.isfinite(hi)
                if good.any(): ax.vlines(x[good],lo[good],hi[good],color=line.get_color(),linewidth=1)
            ax.set_xticks(range(len(labels)),labels,rotation=50,ha='right',fontsize=7)
            ax.set_ylim(-.03,1.03)
            ax.set_ylabel('Association regulatory-proxy FDP' if metric=='association_fdp' else metric.replace('_',' '))
            ax.set_title(f'{key[0]}; N={key[1]}; QTL={key[2]}; PCT={key[3]}',fontsize=8)
            if ax.get_legend_handles_labels()[0]: ax.legend(fontsize=7,ncol=3)
            else: ax.text(.5,.5,'Metric undefined: no qualifying predictions',ha='center',transform=ax.transAxes,fontsize=8)
        for ax in list(axes.flat)[len(settings):]: ax.set_visible(False)
        fig.tight_layout(); save(fig,name)
    panel('fdp','false_discovery_proportion','scenario')
    panel('direction_accuracy','direction_accuracy','scenario')
    panel('fdp','ld_pleiotropy_confounding','case','LD_|horizontal|direct_|confound')
    panel('directional_sensitivity','unequal_power','case','power_')
    panel('association_fdp','association_relationship_fdp','scenario')
    panel('sensitivity','threshold_sensitivity','scenario')
    d=summary.loc[(summary.stratum=='all')&(summary.analysis=='end_to_end')&summary.method.isin(major)]
    settings=list(d.groupby(['setting_id','sample_size']))
    fig,axes=plt.subplots(1,max(1,len(settings)),figsize=(5*max(1,len(settings)),4.5),squeeze=False)
    markers={(0.05,0.05):'o',(0.01,0.01):'s',(0.05,0.01):'^',(0.01,0.05):'D'}
    for ax,(key,part) in zip(axes.flat,settings):
        for method in major:
            sub=part.loc[part.method==method].pivot_table(index=['qtl_alpha','pct_alpha'],columns='metric',values='mean')
            if not {'sensitivity','precision'}<=set(sub.columns): continue
            labelled=False
            for index,row in sub.iterrows():
                if not np.isfinite(row.sensitivity) or not np.isfinite(row.precision): continue
                ax.plot(row.sensitivity,row.precision,markers.get(index,'o'),color=colors[method],
                        label=method if not labelled else None,markersize=5); labelled=True
        ax.set(xlim=(-.03,1.03),ylim=(-.03,1.03),xlabel='Sensitivity (true L → E)',ylabel='Precision (L → E)')
        ax.set_title(f'{key[0]}; N={key[1]}')
        if ax.get_legend_handles_labels()[0]: ax.legend(fontsize=8)
    fig.suptitle('Threshold markers (QTL/PCT): ○ .05/.05; □ .01/.01; △ .05/.01; ◇ .01/.05',fontsize=9)
    fig.tight_layout(); save(fig,'sensitivity_precision')
