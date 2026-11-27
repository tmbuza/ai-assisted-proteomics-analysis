"""PNG-only figures, with saved display tables supplied by the workflow."""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.transforms import Bbox
import seaborn as sns
BLUE='#244a73';TEAL='#008b87';RED='#cf5c64';GREY='#b8c1cb';GOLD='#dc9a36'
sns.set_theme(style='whitegrid',context='notebook',font_scale=1.05)
plt.rcParams.update({'font.family':'DejaVu Sans','axes.titleweight':'bold','axes.titlesize':13,'axes.labelsize':11,'grid.alpha':.22,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white','savefig.facecolor':'white'})
def all_plots(dest,tag,raw,log,norm,m,cfg,res,qc,offsets,pca,variance,complete,corr,heat,top,sensitivity,ann):
    dest.mkdir(parents=True,exist_ok=True)
    groups=[cfg['denominator'],cfg['numerator']];pal={groups[0]:BLUE,groups[1]:TEAL};cols=[pal[g] for g in m.group]
    pending_labels=[]
    def protein_label(i,sep=' '):
        gene=ann.loc[i,'gene_symbol'].split(';')[0] or str(i)
        return str(i) if gene==str(i) else gene+sep+'['+str(i)+']'
    def defer_label(ax,x,y,text):
        pending_labels.append((ax,float(x),float(y),str(text)))
    def place_labels(fig):
        # Greedy, deterministic placement in display coordinates after final layout.
        fig.canvas.draw();renderer=fig.canvas.get_renderer();placed=[]
        for ax,x,y,label in pending_labels:
            if ax.figure is not fig:continue
            bounds=ax.get_window_extent(renderer).padded(-3)
            obstacles=[]
            for collection in ax.collections:
                xy=np.ma.filled(collection.get_offsets(),np.nan)
                if len(xy):
                    xy=ax.transData.transform(xy)
                    obstacles.extend([Bbox.from_extents(px-5,py-5,px+5,py+5) for px,py in xy if np.isfinite([px,py]).all()])
            legend=ax.get_legend()
            if legend is not None:obstacles.append(legend.get_window_extent(renderer))
            annotation=ax.annotate(label,(x,y),xytext=(7,7),textcoords='offset points',fontsize=8.5,
                arrowprops=dict(arrowstyle='-',color='#8292a3',lw=.6),zorder=6,
                bbox=dict(boxstyle='round,pad=.12',fc='white',ec='none',alpha=.85))
            candidates=[]
            for radius in [9,17,27,40,56,75,96]:
                for dx,dy in [(radius,radius),(radius,-radius),(-radius,radius),(-radius,-radius),(0,radius),(0,-radius),(radius,0),(-radius,0)]:
                    annotation.set_position((dx,dy));annotation.set_ha('left' if dx>=0 else 'right');annotation.set_va('bottom' if dy>=0 else 'top')
                    annotation.update_positions(renderer)
                    box=annotation.get_bbox_patch()
                    # Text bbox, rather than the connector spanning back to the point.
                    annotation.update_bbox_position_size(renderer)
                    extent=box.get_window_extent(renderer).padded(2)
                    inside=(extent.x0>=bounds.x0 and extent.x1<=bounds.x1 and extent.y0>=bounds.y0 and extent.y1<=bounds.y1)
                    collisions=sum(extent.overlaps(b) for owner,b in placed if owner is ax)
                    point_hits=sum(extent.overlaps(b) for b in obstacles)
                    score=(0 if inside else 100000)+collisions*10000+point_hits*100+radius
                    candidates.append((score,dx,dy,extent))
            _,dx,dy,extent=min(candidates,key=lambda a:a[0]);annotation.set_position((dx,dy));annotation.set_ha('left' if dx>=0 else 'right');annotation.set_va('bottom' if dy>=0 else 'top');placed.append((ax,extent))
    def group_strip(ax,axis='x'):
        rgb=np.array([matplotlib.colors.to_rgb(pal[g]) for g in m.group])
        bar=ax.inset_axes([0,1.012,1,.025] if axis=='x' else [-.035,0,.025,1])
        bar.imshow(rgb[None,:,:] if axis=='x' else rgb[:,None,:],aspect='auto',interpolation='nearest')
        bar.set_xticks([]);bar.set_yticks([])
        for spine in bar.spines.values():spine.set_visible(False)
    def group_legend(ax):
        legend=ax.legend(handles=[Patch(facecolor=pal[g],label=g) for g in groups],frameon=False,
            loc='lower center',bbox_to_anchor=(.5,1.045),ncol=2,fontsize=9)
        legend.set_in_layout(False)
    def effect_legend(ax):
        handles=[Line2D([],[],marker='o',ls='',color=c,label=l,markersize=5) for c,l in [(TEAL,'Higher: both cutoffs'),(RED,'Lower: both cutoffs'),(GREY,'Other shown proteins')]]
        legend=ax.legend(handles=handles,frameon=False,loc='lower center',bbox_to_anchor=(.5,1.02),ncol=3,fontsize=8)
        legend.set_in_layout(False)
    def save(fig,name,title,sub):
        fig.text(.08,.985,title,ha='left',va='top',fontsize=16,fontweight='bold',color=BLUE)
        short_tag='SYNTHETIC • fictional proteins' if tag.startswith('SYNTHETIC') else ('PUBLISHED • exploratory' if tag.startswith('PUBLISHED') else 'YOUR STUDY')
        fig.text(.08,.925,short_tag+'  |  '+sub,ha='left',va='top',fontsize=9,color='#57677a')
        fig.tight_layout(rect=[.02,.02,.99,.82]);place_labels(fig);fig.savefig(dest/(name+'.png'),dpi=180);plt.close(fig)
    def scatter_effect(ax,x,y):
        ax.scatter(x,y,s=13,color=GREY,alpha=.55,linewidth=0,rasterized=True)
        for sign,col in [(1,TEAL),(-1,RED)]:
            z=res.highlight&(np.sign(res.log2_fold_change)==sign)
            ax.scatter(x[z],y[z],s=22,color=col,alpha=.8,linewidth=0)
    fig,axes=plt.subplots(1,2,figsize=(12,5))
    axes[0].bar(qc.index,qc.detected,color=cols);axes[0].set(ylabel='Observed protein groups',title='Measurement coverage')
    axes[1].bar(qc.index,qc.missing_fraction*100,color=cols);axes[1].set(ylabel='Missing measurements (%)',title='Completeness varies by sample',ylim=(0,100))
    for ax in axes:ax.tick_params(axis='x',rotation=60);ax.grid(axis='x',visible=False)
    save(fig,'sample-completeness','Start with sample coverage','All input protein groups; no samples removed')
    order=log.isna().mean(axis=1).sort_values(kind='stable').index
    fig,ax=plt.subplots(figsize=(10,6));ax.imshow(log.loc[order].isna(),aspect='auto',interpolation='nearest',cmap=ListedColormap(['#e8edf2',TEAL]),vmin=0,vmax=1)
    ax.set(xticks=range(len(m)),xticklabels=m.index,ylabel='Protein groups ordered by missing fraction',xlabel='Sample');ax.tick_params(axis='x',rotation=60)
    group_strip(ax);group_legend(ax)
    save(fig,'missingness','Missing values are part of the data','Teal = missing; grey = observed')
    fig,axes=plt.subplots(1,2,figsize=(12,5))
    panel_titles=['Source LFQ · log2','Primary: no extra normalization (unchanged)'] if cfg['normalization']=='none' else ['Before additional normalization','Primary: median alignment']
    for ax,table,title in zip(axes,[log,norm],panel_titles):
        b=ax.boxplot([table[c].dropna() for c in table],patch_artist=True,showfliers=False,tick_labels=table.columns)
        for patch,c in zip(b['boxes'],cols):patch.set_facecolor(c);patch.set_alpha(.7)
        ax.set(title=title,ylabel='Log2 abundance');ax.tick_params(axis='x',rotation=60)
    save(fig,'normalization','Inspect distributions before interpreting changes','No additional normalization; panels intentionally identical' if cfg['normalization']=='none' else 'Observed values; sample medians aligned')
    fig,ax=plt.subplots(figsize=(9,5));ax.scatter(log.mean(axis=1),log.isna().mean(axis=1)*100,s=14,alpha=.35,color=TEAL,linewidth=0)
    ax.set(xlabel='Mean observed log2 abundance',ylabel='Missing measurements (%)')
    save(fig,'abundance-missingness','Weak signals and absent measurements','Observed means; missing measurements remain missing')
    fig,ax=plt.subplots(figsize=(9,6))
    if len(pca):
        for g in groups:
            ids=m.index[m.group==g];ax.scatter(pca.loc[ids,'PC1'],pca.loc[ids,'PC2'],s=100,color=pal[g],label=g,edgecolor='white',linewidth=1)
            for sample in ids:defer_label(ax,pca.loc[sample,'PC1'],pca.loc[sample,'PC2'],sample)
        ax.margins(x=.16,y=.18)
        legend=ax.legend(frameon=False,loc='lower center',bbox_to_anchor=(.5,1.02),ncol=2,fontsize=9);legend.set_in_layout(False);ax.set(xlabel=f'PC1 ({variance[0]*100:.1f}%)',ylabel=f'PC2 ({variance[1]*100:.1f}%)')
    else:ax.text(.5,.5,'Too few complete, variable proteins for PCA',transform=ax.transAxes,ha='center')
    save(fig,'pca','Explore sample structure',f'{len(complete):,} complete proteins; centered, not scaled')
    fig,ax=plt.subplots(figsize=(9,7));sns.heatmap(corr,cmap='Blues',vmin=0,vmax=1,square=True,annot=len(m)<=8,fmt='.2f',ax=ax,cbar_kws={'label':'Pearson r'})
    group_strip(ax);group_legend(ax)
    ax.tick_params(axis='x',labelrotation=60)
    save(fig,'sample-correlation','Check similarity between samples','Pearson correlation on complete variable proteins')
    fig,ax=plt.subplots(figsize=(10,6));y=-np.log10(res.q_value.clip(lower=1e-300));scatter_effect(ax,res.log2_fold_change,y)
    ax.axhline(-np.log10(cfg['fdr']),color=BLUE,ls='--',lw=1)
    for v in [-cfg['effect_threshold'],cfg['effect_threshold']]:ax.axvline(v,color=GREY,ls='--',lw=1)
    ax.text(.99,-np.log10(cfg['fdr'])+.035,f'BH-adjusted p = {cfg["fdr"]:g}',transform=ax.get_yaxis_transform(),ha='right',va='bottom',fontsize=8,color=BLUE,bbox=dict(fc='white',ec='none',alpha=.9))
    ax.text(.02,.02,f'Effect cutoff: |log2 difference| ≥ {cfg["effect_threshold"]:g}',transform=ax.transAxes,fontsize=8,color='#526477',bbox=dict(fc='white',ec='none',alpha=.9))
    ax.margins(x=.13,y=.2);ax.set_ylim(bottom=0);effect_legend(ax)
    labels=res[res.highlight].sort_values('q_value').head(5)
    for i,row in enumerate(labels.itertuples()):
        label=ann.loc[row.Index,'gene_symbol'].split(';')[0] or row.Index
        defer_label(ax,row.log2_fold_change,-np.log10(max(row.q_value,1e-300)),label)
    ax.set(xlabel=f'Log2 fold change: {groups[1]} − {groups[0]}',ylabel='−log10(BH-adjusted p-value)')
    save(fig,'volcano','Balance effect size and statistical evidence','Observed log2 differences and BH-adjusted p-values')
    fig,ax=plt.subplots(figsize=(10,5));scatter_effect(ax,res.mean_log2,res.log2_fold_change);ax.axhline(0,color=BLUE,lw=1)
    ax.set(xlabel='Mean observed normalized log2 abundance',ylabel=f'Log2 fold change: {groups[1]} − {groups[0]}')
    for v in [-cfg['effect_threshold'],cfg['effect_threshold']]:ax.axhline(v,color=GREY,ls='--',lw=.8)
    effect_legend(ax)
    ax.text(.99,.02,f'Cutoffs: adjusted p ≤ {cfg["fdr"]:g}; |log2 difference| ≥ {cfg["effect_threshold"]:g}',transform=ax.transAxes,ha='right',fontsize=8,bbox=dict(fc='white',ec='none',alpha=.9))
    save(fig,'ma','Does change depend on signal strength?','Missing values remain missing; fold changes use observed group means')
    fig,ax=plt.subplots(figsize=(10,7))
    if len(heat):
        sns.heatmap(heat,cmap='vlag',center=0,vmin=-2.5,vmax=2.5,ax=ax,cbar_kws={'label':'Row z-score'})
        group_strip(ax);group_legend(ax)
        ax.set_facecolor('#dadfe4');ax.set(ylabel='Most variable complete protein groups',xlabel='Sample')
    else:ax.text(.5,.5,'Too few complete proteins',ha='center')
    save(fig,'protein-heatmap','See protein patterns across individual samples','Top 25 complete proteins by variance; row z-scores')
    fig,ax=plt.subplots(figsize=(10,6))
    for j,(idx,row) in enumerate(top.iloc[::-1].iterrows()):
        ax.plot([row.ci_low,row.ci_high],[j,j],color=TEAL,lw=2);ax.scatter(row.log2_fold_change,j,color=TEAL,s=38,zorder=3)
    ax.set(yticks=range(len(top)),yticklabels=[protein_label(i) for i in top.index[::-1]],xlabel=f'Log2 fold change: {groups[1]} − {groups[0]}');ax.axvline(0,color=GREY,ls='--')
    save(fig,'effect-intervals','Show uncertainty alongside estimated change','Top 10 by adjusted p; nominal 95% Welch intervals')
    selected=top.index[:4];fig,axes=plt.subplots(1,max(1,len(selected)),figsize=(max(8,3*len(selected)),5),squeeze=False)
    rng=np.random.default_rng(2711)
    for ax,i in zip(axes.ravel(),selected):
        for j,g in enumerate(groups):
            vals=norm.loc[i,m.group==g].dropna();ax.scatter(j+rng.uniform(-.07,.07,len(vals)),vals,s=48,color=pal[g],edgecolor='white',zorder=3)
            if len(vals):ax.plot([j-.18,j+.18],[vals.mean()]*2,color=pal[g],lw=2)
        ax.set(xticks=[0,1],xticklabels=groups,title=protein_label(i,sep='\n'),ylabel='Normalized log2 abundance');ax.tick_params(axis='x',rotation=30)
    save(fig,'individual-proteins','Inspect the measurements behind the summary','Points = observed replicates; line = group mean')
    fig,ax=plt.subplots(figsize=(9,5));ax.scatter(norm.mean(axis=1),norm.std(axis=1),s=12,alpha=.3,color=BLUE,linewidth=0);ax.set(xlabel='Mean observed log2 abundance',ylabel='Across-sample standard deviation')
    save(fig,'mean-variance','Look for abundance-dependent variability','Across-sample spread includes group effects and noise')
    fig,axes=plt.subplots(1,2,figsize=(12,5));axes[0].hist(res.p_value.dropna(),bins=np.linspace(0,1,26),color=BLUE,edgecolor='white');axes[0].set(xlabel='Unadjusted p-value',ylabel='Tested protein groups')
    counts=res.status.value_counts();axes[1].barh(counts.index,counts,color=[TEAL if s=='tested' else GREY for s in counts.index]);axes[1].set(xlabel='Protein groups',title='Keep the testing denominator visible')
    save(fig,'testing-audit','Audit the evidence and the untested proteins','BH covers all valid tests; untested groups remain visible')
    fig,axes=plt.subplots(1,2,figsize=(12,5));valid=sensitivity[['primary_log2_fold_change','alternative_log2_fold_change']].dropna();axes[0].scatter(valid.iloc[:,0],valid.iloc[:,1],s=10,alpha=.4,color=TEAL,linewidth=0)
    if len(valid):
        low=valid.min().min();high=valid.max().max();axes[0].plot([low,high],[low,high],ls='--',color=GREY)
    method_name={'none':'No extra normalization','median':'Median alignment'}
    alternative='none' if cfg['normalization']=='median' else 'median'
    primary_name=method_name[cfg['normalization']];alternative_name=method_name[alternative]
    axes[0].set(xlabel=primary_name+'\nLog2 fold change',ylabel=alternative_name+'\nLog2 fold change')
    cc=[int(sensitivity.primary_highlight.sum()),int(sensitivity.alternative_highlight.sum())];axes[1].bar([0,1],cc,color=[TEAL,BLUE]);axes[1].set(xticks=[0,1],xticklabels=[primary_name.replace('normalization','\nnormalization'),alternative_name.replace('normalization','\nnormalization')],ylabel='Proteins meeting both cutoffs');axes[1].bar_label(axes[1].containers[0],padding=4,fontsize=11);axes[1].set_ylim(0,max(cc+[1])*1.18)
    save(fig,'normalization-sensitivity','Ask whether preprocessing changes the conclusion','Same coverage rule; only additional normalization changes')
