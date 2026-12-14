import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata
from .common import tsv, sha
from .genotypes import load_vcf, standardize, choose_ld_pair, write_vcf,hwe_exact

def generate(config, out):
    out=Path(out); out.mkdir(parents=True, exist_ok=True)
    s=config['simulation']; rng=np.random.default_rng(s['seed'])
    G,V,samples,meta=load_vcf(config['genotypes']['path'])
    if config['genotypes'].get('annotation_path'):
        genotype_annotation=pd.read_csv(config['genotypes']['annotation_path'],sep='\t')
        V=V.merge(genotype_annotation[['snp_id','region_id']],on='snp_id',how='left',validate='one_to_one')
    n=s['sample_size']
    if n>len(samples):
        raise ValueError(f'{n} requested, only {len(samples)} real individuals; sampling with replacement is prohibited')
    idx=np.sort(rng.choice(len(samples),n,replace=False)); G=G[:,idx]; samples=[samples[i] for i in idx]
    af=G.mean(axis=1)/2; V['hwe_p']=[hwe_exact(gt) for gt in G]
    autosomal=V.chrom.str.removeprefix('chr').isin([str(i) for i in range(1,23)])
    keep=autosomal & (np.minimum(af,1-af)>=config['genotypes']['maf']) & (G.std(axis=1)>0) & (V.hwe_p>1e-6)
    G,V=G[keep],V.loc[keep].reset_index(drop=True)
    if len(V)>s['max_snps']:
        take=np.sort(rng.choice(len(V),s['max_snps'],replace=False)); G,V=G[take],V.iloc[take].reset_index(drop=True)
    if len(V)<10:
        raise ValueError('Too few eligible real SNPs')
    cov=rng.normal(size=(n,s['measured_covariates']))
    pc=s['genotype_pcs']
    if pc:
        Z=np.array([standardize(x) for x in G]).T
        U,_,_=np.linalg.svd(Z,full_matrices=False); cov=np.column_stack([cov,U[:,:pc]*np.sqrt(n-1)])
    X=np.column_stack([np.ones(n),cov])
    truth=[]; annotation=[]; expression=[]; background_truth=[]
    def add(gene,kind,chrom,pos,y):
        annotation.append(dict(chrom=chrom,start=int(pos)-1,end=int(pos),pid=gene,gid=gene,strand='+',kind=kind))
        expression.append(y)
    for case in s['cases']:
        for k in range(case.get('pairs',s['pairs_per_case'])):
            scenario=case['scenario']; direction=case.get('direction','L_to_E')
            i,j,ld=choose_ld_pair(G,V,case.get('ld_r2',s['ld_r2']),rng,s['ld_tolerance'])
            zi,zj=standardize(G[i]),standardize(G[j])
            # Optional polygenic exposure: independently standardize its real cis genetic score.
            ksnps=s['causal_snps']
            local=np.flatnonzero((V.chrom==V.iloc[i].chrom)&(abs(V.pos-V.iloc[i].pos)<900_000))
            local=local[(local!=i)&(local!=j)]
            if ksnps-1>len(local):
                raise ValueError('Insufficient SNPs for configured local genetic architecture')
            extra=rng.choice(local,ksnps-1,replace=False)
            genetic_score=zi+sum((standardize(G[h]) for h in extra),start=np.zeros(n))
            score_sd=float(np.std(genetic_score,ddof=1)); z=standardize(genetic_score)
            hL=case.get('h2_L',s['h2_L']); hE=case.get('h2_E',s['h2_E'])
            b=case.get('mediation',s['mediation']); d=case.get('direct',s['direct'])
            c=case.get('confounding',s['confounding']) if scenario=='S6' else 0.
            aL=aE=bLE=bEL=0.
            nL=case.get('noise_L',1.); nE=case.get('noise_E',1.)
            # h2_L/h2_E are exogenous genetic variance controls, not total downstream h2.
            if scenario in ('S1','S5','S6','S7'): aL=np.sqrt(hL)
            if scenario=='S2': aE=np.sqrt(hE)
            if scenario=='S3': aL,aE=np.sqrt(hL),case.get('direct_E',np.sqrt(hE))
            if scenario=='S4': aL,aE=np.sqrt(hL),np.sqrt(hE)
            if scenario in ('S1','S5'): bLE=b
            if scenario=='S2': bEL=b
            if scenario=='S5': aE=d
            if scenario=='S5' and case.get('direction')=='E_to_L':
                # Symmetric mediated-pleiotropy stress: G -> E -> L plus G -> L.
                aL,aE,bLE,bEL=d,np.sqrt(hE),0.,b
            if scenario=='S6':
                topology=case.get('topology','noncausal')
                if case.get('genetic_targets','L')=='both': aE=np.sqrt(hE)
                if topology=='forward': bLE=b
                elif topology=='reverse': aL=0.; aE=np.sqrt(hE); bEL=b
                elif topology!='noncausal': raise ValueError('Unknown S6 topology')
            if scenario=='S7':
                if direction=='L_to_E': bLE=b
                elif direction=='E_to_L': aL=0.; aE=np.sqrt(hE); bEL=b
                else: raise ValueError('S7 must be forward or reverse')
            u=rng.normal(size=n)
            resL=nL*np.sqrt(s['residual_variance']*max(1-hL,0))
            resE=nE*np.sqrt(s['residual_variance']*max(1-hE,0))
            if resL<=0 or resE<=0: raise ValueError('Positive residual variation required')
            gL=aL*z; gE=aE*(zj if scenario=='S4' else z)
            epsL=rng.normal(size=n)*resL; epsE=rng.normal(size=n)*resE
            cov_effect=.15*cov.sum(axis=1)
            if bEL:
                E=gE+c*u+epsE+cov_effect; L=gL+bEL*E+c*u+epsL+cov_effect
                total_gL=gL+bEL*gE; total_gE=gE
            else:
                L=gL+c*u+epsL+cov_effect; E=gE+bLE*L+c*u+epsE+cov_effect
                total_gL=gL; total_gE=gE+bLE*gL
            lid=f'L_{len(truth):06d}'; eid=f'E_{len(truth):06d}'
            add(lid,'lncRNA',V.iloc[i].chrom,V.iloc[i].pos+2,L)
            add(eid,'protein_coding',V.iloc[j].chrom,V.iloc[j].pos+3,E)
            causal1=[V.iloc[h].snp_id for h in [i,*extra]] if aL else []
            causal2=([V.iloc[j].snp_id] if scenario=='S4' else [V.iloc[h].snp_id for h in [i,*extra]]) if aE else []
            def effects(coefficient,indices,normalizer):
                return json.dumps([dict(snp_id=V.iloc[h].snp_id,
                    beta_standardized_dosage=float(coefficient/normalizer),
                    beta_raw_dosage=float(coefficient/normalizer/np.std(G[h],ddof=1)))
                    for h in indices],separators=(',',':')) if coefficient else '[]'
            effectsL=effects(aL,[i,*extra],score_sd)
            effectsE=effects(aE,[j] if scenario=='S4' else [i,*extra],1. if scenario=='S4' else score_sd)
            truth.append(dict(simulation_id=s['id'],repetition=s['repetition'],scenario=scenario,
                case=case['name'],sample_size=n,eLncRNA=lid,eGene=eid,
                locus_chrom=str(V.iloc[i].chrom),locus_anchor_pos=int(V.iloc[i].pos),
                locus_id=str(V.iloc[i].get('region_id',f'{V.iloc[i].chrom}:{int(V.iloc[i].pos)//2000000}')),
                maf_anchor_1=float(min(G[i].mean()/2,1-G[i].mean()/2)),
                maf_anchor_2=float(min(G[j].mean()/2,1-G[j].mean()/2)),
                truth_direction='L_to_E' if bLE else 'E_to_L' if bEL else 'none',
                causal_snps_L=';'.join(causal1),causal_snps_E=';'.join(causal2),
                causal_coordinates_L=';'.join(f'{V.iloc[h].chrom}:{V.iloc[h].pos}' for h in [i,*extra]) if aL else '',
                causal_coordinates_E=(f'{V.iloc[j].chrom}:{V.iloc[j].pos}' if scenario=='S4' else
                    ';'.join(f'{V.iloc[h].chrom}:{V.iloc[h].pos}' for h in [i,*extra])) if aE else '',
                anchor_snp_1=V.iloc[i].snp_id,anchor_snp_2=V.iloc[j].snp_id,
                direct_L=aL,direct_E=aE,mediation_L_to_E=bLE,mediation_E_to_L=bEL,
                direct_snp_effects_L=effectsL,direct_snp_effects_E=effectsE,
                mediated_snp_effects_E=effects(bLE*aL,[i,*extra],score_sd),
                mediated_snp_effects_L=effects(bEL*aE,[i,*extra],score_sd),
                mediated_genetic_component_E=bLE*aL,mediated_genetic_component_L=bEL*aE,
                confound_L=c,confound_E=c,residual_sd_L=resL,residual_sd_E=resE,
                measured_covariate_coefficient=0.15,
                target_h2_L=hL,target_h2_E=hE,noise_L=nL,noise_E=nE,
                realized_genetic_variance_ratio_L=np.var(total_gL)/np.var(L),
                realized_genetic_variance_ratio_E=np.var(total_gE)/np.var(E),
                ld_r2=ld,ld_target=case.get('ld_r2',s['ld_r2']),
                noncausal=(bLE==0 and bEL==0)))
    for k in range(s['background_transcripts']):
        i=int(rng.integers(len(V))); h=s['background_h2'] if rng.random()<s['background_causal_fraction'] else 0.
        if h and 'background_h2_range' in s:
            h=float(rng.uniform(*s['background_h2_range']))
        y=np.sqrt(h)*standardize(G[i])+np.sqrt(1-h)*rng.normal(size=n)+.15*cov.sum(axis=1)
        fraction=s.get('background_lncRNA_fraction')
        kind=('lncRNA' if k<int(s['background_transcripts']*fraction) else 'protein_coding') if fraction is not None else ('lncRNA' if k%2==0 else 'protein_coding')
        add(f'BG_{k:06d}',kind,V.iloc[i].chrom,V.iloc[i].pos+5+k%300,y)
        background_truth.append(dict(gene_id=f'BG_{k:06d}',kind=kind,genetic_effect_present=bool(h),
            causal_snp=str(V.iloc[i].snp_id) if h else '',h2_control=float(h),beta_standardized=float(np.sqrt(h)),
            residual_sd=float(np.sqrt(1-h)),chrom=str(V.iloc[i].chrom),pos=int(V.iloc[i].pos+5+k%300),
            locus_id=str(V.iloc[i].get('region_id',f'{V.iloc[i].chrom}:{int(V.iloc[i].pos)//2000000}'))))
    raw=np.array(expression); ann=pd.DataFrame(annotation)
    observed=raw
    measurement=config.get('measurement')
    if measurement:
        from .measurement import observe
        observed,measurement_audit=observe(raw,ann.kind.to_numpy(),measurement['reliability'],s['seed'])
        measurement_audit.insert(0,'pid',ann.pid.to_numpy())
        tsv(measurement_audit,out/'measurement_audit.tsv')
        tsv(pd.DataFrame(observed,index=ann.pid,columns=samples).rename_axis('pid').reset_index(),out/'expression_observed.tsv')
    normalized=np.array([norm.ppf((rankdata(row)-.5)/n) for row in observed])
    adjusted=normalized-(X@np.linalg.lstsq(X,normalized.T,rcond=None)[0]).T
    write_vcf(out/'genotypes.vcf',G,V,samples,meta)
    tsv(V,out/'snps.tsv'); tsv(ann,out/'transcripts.tsv')
    for name,mat in [('expression_sem',raw),('expression_normalized',normalized),('expression_adjusted',adjusted)]:
        tsv(pd.DataFrame(mat,index=ann.pid,columns=samples).rename_axis('pid').reset_index(),out/f'{name}.tsv')
    tsv(pd.DataFrame(cov.T,index=[f'C{k}' for k in range(cov.shape[1])],columns=samples).rename_axis('id').reset_index(),out/'covariates.tsv')
    # BEDs are coordinate sorted, keeping row/sample alignment explicit.
    for kind in ['lncRNA','protein_coding']:
        for status,mat in [('normalized',normalized),('adjusted',adjusted)]:
            bed=pd.concat([ann.drop(columns='kind'),pd.DataFrame(mat,columns=samples)],axis=1)
            bed=bed.loc[ann.kind==kind].sort_values(['chrom','start','pid']).rename(columns={'chrom':'#chr'})
            tsv(bed,out/f'{kind}.{status}.bed')
    truth=pd.DataFrame(truth); tsv(truth,out/'ground_truth.tsv')
    tsv(pd.DataFrame(background_truth),out/'background_ground_truth.tsv')
    # Candidate list is a prespecified measurement universe, includes every topology and null.
    tsv(truth[['eLncRNA','eGene']],out/'candidates.tsv')
    (out/'config.json').write_text(json.dumps(config,indent=2),encoding='utf-8')
    (out/'manifest.json').write_text(json.dumps(dict(genotype_source_sha256=sha(config['genotypes']['path']),
         samples=samples,seed=s['seed'],assembly=config['genotypes']['assembly'],
         design='mechanistic structural expression; INT then measured-covariate residualization',
         background_transcripts=s['background_transcripts']),indent=2),encoding='utf-8')
    return truth
