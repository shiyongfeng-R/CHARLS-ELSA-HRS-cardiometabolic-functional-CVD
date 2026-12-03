# Main Figures 1-3 (V43). Reads aggregate CSV outputs only (disposition ledger, Table 2 estimates,
# date-based standardised probabilities); no participant-level data. Replace <LOCAL_ROOT>/<OUTPUT_DIR>.
import csv, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D
import re
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
OUT='<OUTPUT_DIR>/'
C3=['CHARLS','ELSA','HRS']
# ---------------- Figure 1 ----------------
led=list(csv.DictReader(open('<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade/tables/supplementary/Supplementary_Table_24_V35_participant_disposition_ledger.csv')))
short={'Exposure frame':'Exposure frame','Definitive states at T-4 and T0':'Definitive joint states\nat both assessments',
 'Age 45 years or older at T0':'Age ≥45 years at T0','CVD-free through T0':'CVD-free at the landmark',
 'Post-T0 outcome record and positive follow-up':'Post-T0 outcome and\npositive follow-up','Final corrected V35 sample':'Final analytic sample'}
fig=plt.figure(figsize=(6.5,8.25),dpi=300)
axA=fig.add_axes([0.13,0.835,0.84,0.135])
tl={'CHARLS':(2011,2015,2018,2020),'ELSA':(2008,2012,2014,2018),'HRS':(2006,2010,2012,2020)}
for k,c in enumerate(C3):
    y=2-k; h,l,s,e=tl[c]
    axA.plot([h,e],[y,y],color='0.7',lw=1,zorder=1)
    axA.plot([s,e],[y,y],color='#56B4E9',lw=7,alpha=.65,solid_capstyle='butt',zorder=2)
    axA.scatter([h],[y],s=55,marker='o',facecolor='white',edgecolor='black',zorder=3)
    axA.scatter([l],[y],s=55,marker='s',facecolor='#D55E00',edgecolor='black',zorder=3)
axA.set_yticks([2,1,0]); axA.set_yticklabels(C3); axA.set_ylim(-.6,2.6); axA.set_xlim(2005.5,2020.5)
axA.set_xticks(range(2006,2021,2)); axA.set_xlabel('Calendar year')
for sp in ('top','right'): axA.spines[sp].set_visible(False)
axA.set_title('A. Landmark design',loc='left',fontweight='bold',fontsize=11,x=-0.12)
hnd=[Line2D([],[],marker='o',ls='',mfc='white',mec='black',ms=7,label='Historical assessment (T−4)'),
     Line2D([],[],marker='s',ls='',mfc='#D55E00',mec='black',ms=7,label='Landmark assessment (T0)'),
     Line2D([],[],color='#56B4E9',alpha=.65,lw=7,label='Follow-up')]
axA.legend(handles=hnd,loc='upper center',bbox_to_anchor=(0.43,-0.40),ncol=3,frameon=False,fontsize=10,handlelength=1.6,columnspacing=1.0)
axB=fig.add_axes([0.02,0.005,0.96,0.685]); axB.set_xlim(0,3); axB.set_ylim(-0.25,6.75); axB.axis('off')
fig.text(0.02,0.705,'B. Participant selection',fontweight='bold',fontsize=11)
bw,bh=0.92,0.80
for j,c in enumerate(C3):
    rows=[r for r in led if r['cohort']==c]; rows.sort(key=lambda r:int(r['stage_order']))
    x=j+0.5
    axB.text(x,6.55,c,ha='center',va='center',fontweight='bold',fontsize=11)
    for r in rows:
        o=int(r['stage_order']); yc=6.6-o*1.05
        n=int(r['n']); ex=r['excluded_from_previous']
        lab=short[r['stage']]+f'\nn = {n:,}'+(f'\nExcluded: {int(ex):,}' if ex not in ('','0') else '')
        axB.add_patch(Rectangle((x-bw/2,yc-bh/2),bw,bh,fill=False,edgecolor='#174A7E',lw=1.1))
        axB.text(x,yc,lab,ha='center',va='center',fontsize=10,linespacing=1.15)
        if o<6:
            axB.annotate('',xy=(x,yc-1.05+bh/2+0.01),xytext=(x,yc-bh/2-0.01),
                         arrowprops=dict(arrowstyle='-|>',color='0.3',lw=1,mutation_scale=10,shrinkA=0,shrinkB=0))
fig.savefig(OUT+'Figure1.png'); fig.savefig(OUT+'Figure1.pdf'); plt.close(fig)

# ---------------- Figure 2 ----------------
rows=list(csv.reader(open('<LOCAL_ROOT>/charls_2/dynamic_burden_results_v35_ehj_methodological_upgrade/tables/main/Table_2_V35_publication_model_results.csv')))
ST=['Cardiometabolic high only','Multidomain vulnerability high only','Dual high']
def parse(s):
    m=re.match(r'([\d.]+) \(([\d.]+)–([\d.]+)\)',s); return tuple(float(v) for v in m.groups())
cur={};his={}
for r in rows[1:]:
    if r[0]=='Current T0 state' and r[1] in ST: cur[r[1]]={c:parse(r[2+i]) for i,c in enumerate(C3)}
    if r[0].startswith('Historical') and r[1] in ST: his[r[1]]={c:parse(r[2+i]) for i,c in enumerate(C3)}
assert len(cur)==3 and len(his)==3, (cur,his)
gp={'CHARLS':'P<0.001','ELSA':'P=0.081','HRS':'P<0.001'}
fig,ax=plt.subplots(2,3,figsize=(6.5,4.6),dpi=300,sharex=True)
for i,(blk,dd,col) in enumerate((('Current T0 state',cur,'#D55E00'),('Historical T−4 state,\nconditional on T0',his,'#0072B2'))):
    for j,c in enumerate(C3):
        a=ax[i,j]; a.axvline(1,color='0.55',lw=.8)
        for k,s in enumerate(ST):
            h,l,u=dd[s][c]; y=2-k
            a.plot([l,u],[y,y],color=col,lw=1.4); a.plot([h],[y],'o',color=col,ms=4.5)
        a.set_xscale('log'); a.set_xlim(0.7,4.2); a.set_xticks([1,1.5,2,3,4]); a.set_xticklabels(['1','1.5','2','3','4'])
        a.minorticks_off(); a.set_ylim(-0.6,2.6); a.set_yticks([2,1,0])
        a.set_yticklabels(['Cardiometabolic\nhigh only','Multidomain\nvulnerability\nhigh only','Dual high'] if j==0 else [],fontsize=9)
        for sp in ('top','right'): a.spines[sp].set_visible(False)
        a.tick_params(labelsize=9)
        if i==0: a.set_title(c,fontweight='bold',fontsize=10)
        if i==1: a.text(4.1,-0.45,'Global '+gp[c],ha='right',va='bottom',fontsize=8.5)
        if j==2: a.text(1.04,0.5,blk,transform=a.transAxes,rotation=270,va='center',ha='left',fontsize=9,fontweight='bold')
fig.supxlabel('Adjusted hazard ratio (log scale)',fontsize=10,y=0.01)
plt.tight_layout(rect=(0,0.02,0.95,1)); fig.savefig(OUT+'Figure2.png'); fig.savefig(OUT+'Figure2.pdf'); plt.close(fig)

# ---------------- Figure 3 ----------------
D=list(csv.DictReader(open('<LOCAL_ROOT>/charls_2/dynamic_burden_results_v39_review2_analyses/results/V39_03_standardised_probabilities_date_based.csv')))
ST4=['Dual low','Cardiometabolic high only','Multidomain vulnerability high only','Dual high']
lab4=['Dual low','Cardiometabolic\nhigh only','Multidomain\nvulnerability\nhigh only','Dual high']
g=lambda c,a,s:[r for r in D if r['cohort']==c and r['assessment'].startswith(a) and r['state']==s][0]
CUR,HIS='#D55E00','#0072B2'
fig,ax=plt.subplots(2,3,figsize=(6.5,5.6),dpi=300)
for j,c in enumerate(C3):
    a=ax[0,j]
    for i,s in enumerate(ST4):
        r=g(c,'Current',s); p,l,u=[float(r[k])*100 for k in ('probability','p_lo','p_hi')]
        a.errorbar(p,i,xerr=[[p-l],[u-p]],fmt='o',color=CUR,ms=4.5,lw=1.4)
    a.set_yticks(range(4)); a.set_yticklabels(lab4 if j==0 else [],fontsize=9); a.set_title(c,fontsize=10,fontweight='bold'); a.grid(axis='x',alpha=.3)
    a.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(nbins=4,integer=True)); a.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda x,_:f'{x:.0f}%')); a.tick_params(labelsize=9)
    a.set_ylim(-0.6,3.6)
    if j==1: a.set_xlabel('Standardised 5-year CVD probability',fontsize=10)
    b=ax[1,j]
    for i,s in enumerate(ST4[1:]):
        for off,asn,mk,cl,lb in ((-0.14,'Current','o',CUR,'Current T0 state'),(0.14,'Historical','^',HIS,'Historical T−4 state')):
            r=g(c,asn,s); p,l,u=[float(r[k])*100 for k in ('risk_difference','rd_lo','rd_hi')]
            b.errorbar(p,i+off,xerr=[[p-l],[u-p]],fmt=mk,color=cl,ms=4.5,lw=1.4,label=lb if i==0 else None)
    b.axvline(0,color='grey',lw=.8); b.set_yticks(range(3)); b.set_yticklabels(lab4[1:] if j==0 else [],fontsize=9); b.grid(axis='x',alpha=.3)
    b.tick_params(labelsize=9); b.set_ylim(-0.6,2.6)
    if j==1: b.set_xlabel('Difference from dual low (percentage points)',fontsize=10)
fig.text(0.01,0.975,'A. Current T0 joint state',fontsize=10.5,fontweight='bold')
fig.text(0.01,0.485,'B. Probability differences versus dual low',fontsize=10.5,fontweight='bold')
h,l=ax[1,0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=2,frameon=False,fontsize=10)
plt.tight_layout(rect=(0,0.05,1,0.965),h_pad=3.2); fig.savefig(OUT+'Figure3.png'); fig.savefig(OUT+'Figure3.pdf'); plt.close(fig)
print('ok')
