# Main Figures 1-4 for V45. Aggregate CSVs only.
import csv, os, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.lines import Line2D
import matplotlib.ticker as ticker
import re
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
OUT='/workspace/charls-eval/V45_work/figs/'
os.makedirs(OUT, exist_ok=True)
C3=['CHARLS','ELSA','HRS']

# ---------------- Figure 1 ----------------
# Follow-up bar starts at T0; first outcome visit is marked separately.
led=list(csv.DictReader(open('/workspace/charls-eval/v35/tables/supplementary/Supplementary_Table_24_V35_participant_disposition_ledger.csv')))
short={'Exposure frame':'Exposure frame','Definitive states at T-4 and T0':'Definitive joint states\nat both assessments',
 'Age 45 years or older at T0':'Age ≥45 years at T0','CVD-free through T0':'CVD-free at the landmark',
 'Post-T0 outcome record and positive follow-up':'Post-T0 outcome and\npositive follow-up','Final corrected V35 sample':'Final analytic sample'}
fig=plt.figure(figsize=(6.5,8.25),dpi=300)
axA=fig.add_axes([0.13,0.835,0.84,0.135])
# historical, landmark/T0, first outcome visit, last follow-up
tl={'CHARLS':(2011,2015,2018,2020),'ELSA':(2008,2012,2014,2018),'HRS':(2006,2010,2012,2020)}
for k,c in enumerate(C3):
    y=2-k; h,t0,first,e=tl[c]
    axA.plot([h,e],[y,y],color='0.7',lw=1,zorder=1)
    axA.plot([t0,e],[y,y],color='#56B4E9',lw=7,alpha=.65,solid_capstyle='butt',zorder=2)
    axA.scatter([h],[y],s=55,marker='o',facecolor='white',edgecolor='black',zorder=4)
    axA.scatter([t0],[y],s=55,marker='s',facecolor='#D55E00',edgecolor='black',zorder=4)
    axA.scatter([first],[y],s=40,marker='D',facecolor='#009E73',edgecolor='black',zorder=5)
axA.set_yticks([2,1,0]); axA.set_yticklabels(C3); axA.set_ylim(-.6,2.6); axA.set_xlim(2005.5,2020.5)
axA.set_xticks(range(2006,2021,2)); axA.set_xlabel('Calendar year')
for sp in ('top','right'): axA.spines[sp].set_visible(False)
axA.set_title('A. Landmark design',loc='left',fontweight='bold',fontsize=11,x=-0.12)
hnd=[Line2D([],[],marker='o',ls='',mfc='white',mec='black',ms=7,label='Historical assessment (T−4)'),
     Line2D([],[],marker='s',ls='',mfc='#D55E00',mec='black',ms=7,label='Landmark assessment (T0)'),
     Line2D([],[],marker='D',ls='',mfc='#009E73',mec='black',ms=6,label='First outcome visit'),
     Line2D([],[],color='#56B4E9',alpha=.65,lw=7,label='Follow-up (from T0)')]
axA.legend(handles=hnd,loc='upper center',bbox_to_anchor=(0.48,-0.42),ncol=2,frameon=False,fontsize=9,handlelength=1.6,columnspacing=1.0)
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
rows=list(csv.reader(open('/workspace/charls-eval/v35/tables/main/Table_2_V35_publication_model_results.csv')))
ST=['Cardiometabolic high only','Multidomain vulnerability high only','Dual high']
def parse(s):
    m=re.match(r'([\d.]+) \(([\d.]+)–([\d.]+)\)',s); return tuple(float(v) for v in m.groups())
cur={};his={}
for r in rows[1:]:
    if r[0]=='Current T0 state' and r[1] in ST: cur[r[1]]={c:parse(r[2+i]) for i,c in enumerate(C3)}
    if r[0].startswith('Historical') and r[1] in ST: his[r[1]]={c:parse(r[2+i]) for i,c in enumerate(C3)}
gp={'CHARLS':'History P<0.001','ELSA':'History P=0.081','HRS':'History P<0.001'}
ip={'CHARLS':'interaction P=0.373','ELSA':'interaction P=0.777','HRS':'interaction P=0.120'}
fig,ax=plt.subplots(2,3,figsize=(6.5,5.15),dpi=300,sharex=True)
for i,(blk,dd,col) in enumerate((('Current T0 state',cur,'#D55E00'),('Historical T−4 state,\nconditional on T0',his,'#0072B2'))):
    for j,c in enumerate(C3):
        a=ax[i,j]; a.axvline(1,color='0.55',lw=.8)
        for k,s in enumerate(ST):
            h,l,u=dd[s][c]; y=2-k
            a.plot([l,u],[y,y],color=col,lw=1.4); a.plot([h],[y],'o',color=col,ms=4.5)
            a.text(u*1.06,y,f'{h:.2f}',ha='left',va='center',fontsize=7,color=col)
        a.set_xscale('log'); a.set_xlim(0.68,6.2); a.set_xticks([1,1.5,2,3,4]); a.set_xticklabels(['1','1.5','2','3','4'])
        a.minorticks_off(); a.set_ylim(-0.7,2.7); a.set_yticks([2,1,0])
        a.set_yticklabels(['Cardiometabolic\nhigh only','Multidomain\nvulnerability\nhigh only','Dual high'] if j==0 else [],fontsize=9)
        for sp in ('top','right'): a.spines[sp].set_visible(False)
        a.tick_params(labelsize=9)
        if i==0:
            a.set_title(c,fontweight='bold',fontsize=10)
        if i==1:
            a.text(0.5,-0.22,gp[c]+'\n'+ip[c],transform=a.transAxes,ha='center',va='top',fontsize=7.5)
        if j==2: a.text(1.04,0.5,blk,transform=a.transAxes,rotation=270,va='center',ha='left',fontsize=9,fontweight='bold')
fig.supxlabel('Adjusted hazard ratio (log scale)',fontsize=10,y=0.04)
plt.tight_layout(rect=(0,0.07,0.95,1)); fig.savefig(OUT+'Figure2.png'); fig.savefig(OUT+'Figure2.pdf'); plt.close(fig)

# ---------------- Figure 3 ----------------
# Shared x-axis ranges across cohorts; noted in the legend.
D=list(csv.DictReader(open('/workspace/charls-eval/V39_analyses/results/V39_03_standardised_probabilities_date_based.csv')))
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
    a.set_xlim(0,40); a.set_xticks([0,10,20,30,40])
    a.xaxis.set_major_formatter(ticker.FuncFormatter(lambda x,_:f'{x:.0f}%')); a.tick_params(labelsize=9)
    a.set_ylim(-0.6,3.6)
    if j==1: a.set_xlabel('Standardised probability of first reported CVD within 5 years',fontsize=9)
    b=ax[1,j]
    for i,s in enumerate(ST4[1:]):
        for off,asn,mk,cl,lb in ((-0.14,'Current','o',CUR,'Current T0 state'),(0.14,'Historical','^',HIS,'Historical T−4 state')):
            r=g(c,asn,s); p,l,u=[float(r[k])*100 for k in ('risk_difference','rd_lo','rd_hi')]
            b.errorbar(p,i+off,xerr=[[p-l],[u-p]],fmt=mk,color=cl,ms=4.5,lw=1.4,label=lb if i==0 else None)
    b.axvline(0,color='grey',lw=.8); b.set_yticks(range(3)); b.set_yticklabels(lab4[1:] if j==0 else [],fontsize=9); b.grid(axis='x',alpha=.3)
    b.set_xlim(-5,25); b.set_xticks([0,10,20])
    b.tick_params(labelsize=9); b.set_ylim(-0.6,2.6)
    if j==1: b.set_xlabel('Difference from dual low (percentage points)',fontsize=10)
fig.text(0.01,0.975,'A. Current T0 joint state',fontsize=10.5,fontweight='bold')
fig.text(0.01,0.485,'B. Probability differences versus dual low',fontsize=10.5,fontweight='bold')
h,l=ax[1,0].get_legend_handles_labels(); fig.legend(h,l,loc='lower center',ncol=2,frameon=False,fontsize=10)
plt.tight_layout(rect=(0,0.05,1,0.965),h_pad=3.2); fig.savefig(OUT+'Figure3.png'); fig.savefig(OUT+'Figure3.pdf'); plt.close(fig)

# ---------------- Figure 4: incremental ΔC ----------------
# Apparent ΔC with Rubin 95% CIs (same scale as Tables 4 and 5).
contrasts=[
    ('Historical four-level state\n(Model B vs A)', {
        'CHARLS':(0.0062,0.0013,0.0110),'ELSA':(0.0016,-0.0014,0.0046),'HRS':(0.0016,-0.0007,0.0038)}),
    ('Functional vulnerability\n(primary; missing coded absent)', {
        'CHARLS':(0.0177,0.0100,0.0254),'ELSA':(0.0166,0.0071,0.0260),'HRS':(0.0102,0.0058,0.0146)}),
    ('Functional vulnerability\n(complete current components)', {
        'CHARLS':(0.0209,0.0121,0.0298),'ELSA':(0.0158,0.0060,0.0256),'HRS':(0.0100,0.0056,0.0144)}),
    ('Functional vulnerability\n(enhanced conventional base)', {
        'CHARLS':(0.0173,0.0090,0.0257),'ELSA':(0.0148,0.0056,0.0240),'HRS':(0.0134,0.0064,0.0205)}),
    ('Functional vulnerability\n(biomarker subsample)', {
        'CHARLS':(0.0176,0.0089,0.0262),'ELSA':(0.0132,0.0028,0.0235),'HRS':(0.0155,0.0073,0.0236)}),
]
cols={'CHARLS':'#D55E00','ELSA':'#0072B2','HRS':'#009E73'}
mk={'CHARLS':'o','ELSA':'s','HRS':'^'}
fig,ax=plt.subplots(figsize=(6.5,5.4),dpi=300)
ax.axvline(0,color='0.55',lw=.8)
nC=len(contrasts)
for i,(lab,dd) in enumerate(contrasts):
    y0=nC-1-i
    for j,c in enumerate(C3):
        est,lo,hi=dd[c]; y=y0+(j-1)*0.22
        ax.plot([lo,hi],[y,y],color=cols[c],lw=1.5)
        ax.plot([est],[y],mk[c],color=cols[c],ms=6,mec='black',mew=0.3,label=c if i==0 else None)
ax.set_yticks(range(nC-1,-1,-1))
ax.set_yticklabels([lab for lab,_ in contrasts],fontsize=9)
ax.set_xlabel('Change in Harrell’s C (ΔC, 95% CI)',fontsize=10)
ax.set_xlim(-0.005,0.035)
ax.set_xticks([0,0.01,0.02,0.03])
ax.grid(axis='x',alpha=.3)
for sp in ('top','right'): ax.spines[sp].set_visible(False)
h,l=ax.get_legend_handles_labels()
# unique labels
seen=set(); H=[]; L=[]
for hh,ll in zip(h,l):
    if ll not in seen:
        seen.add(ll); H.append(hh); L.append(ll)
ax.legend(H,L,loc='lower right',frameon=False,fontsize=9)
plt.tight_layout(); fig.savefig(OUT+'Figure4.png'); fig.savefig(OUT+'Figure4.pdf'); plt.close(fig)
print('wrote figures to', OUT)
