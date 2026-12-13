from pathlib import Path
import json,sys,urllib.request,hashlib
import numpy as np
import pandas as pd
from scipy.stats import t,spearmanr
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
raw=root/'raw'
out=root/'results'
for f in [raw,out]: f.mkdir(exist_ok=True)
spec={'owner':(17,29),'poverty':(103,221),'leaks':(42,80),'rodents':(48,94),'roaches':(107,245),'rental_problems':(2399,1248),'ed5_17':(2379,1196),'ed0_4':(2048,460),'visits5_17':(2379,1195),'visits0_4':(2048,459)}
base='https://raw.githubusercontent.com/nychealth/EHDP-data/production/'
files=['geography/GeoLookup.csv','geography/UHF42.geojson','indicators/metadata/TimePeriods.json','indicators/metadata/metadata.json','LICENSE']+sorted({f'indicators/data/{i}.json' for i,m in spec.values()})
manifest=[]
for f in files:
 p=raw/Path(f).name
 if '--refresh' in sys.argv or not p.exists():
  p.write_bytes(urllib.request.urlopen(base+f,timeout=60).read())
 manifest.append([p.name,base+f,hashlib.sha256(p.read_bytes()).hexdigest()])
pd.DataFrame(manifest,columns=['file','URL','sha256']).to_csv(out/'sources.csv',index=False)
def read(k):return json.loads((raw/(str(k)+'.json')).read_text())
geo=pd.read_csv(raw/'GeoLookup.csv').query("GeoType=='UHF42'").set_index('GeoID')[['Name','Borough']]
frames=[]
for year,tp,acs in [(2014,41,235),(2017,46,255)]:
 d=geo.copy()
 d['year']=year
 for var,(i,m) in spec.items():
  a=pd.DataFrame(read(i))
  b=a[(a.GeoType=='UHF42')&(a.MeasureID==m)&(a.TimePeriodID==(acs if i in [17,103] else tp))].set_index('GeoID')
  assert len(b)==42 and b.index.is_unique and b.Value.notna().all()
  d[var]=b.Value
  d[var+'_flag']=b.Note.fillna('').ne('')
 d['renters']=100-d.owner
 frames.append(d.reset_index())
D=pd.concat(frames,ignore_index=True)
assert len(D)==84 and not D.isna().any().any()
D.to_csv(out/'panel.csv',index=False,float_format='%.4f')
ex=['roaches','leaks','rodents','rental_problems']
ys=['ed5_17','ed0_4']
rows=[]
def model(d,x,y,kind):
 a=(d[x].to_numpy()-D[x].mean())/10
 b=(d.renters.to_numpy()-D.renters.mean())/10
 cols={'constant':np.ones(len(d)),'year2017':(d.year==2017).astype(float),x:a}
 if kind!='year_only':cols.update(poverty10=d.poverty/10,renters10=b)
 if kind=='interaction':cols['interaction']=a*b
 X=np.column_stack(list(cols.values()))
 Y=d[y].to_numpy()
 n,k=X.shape
 B=np.linalg.inv(X.T@X)
 beta=B@X.T@Y
 U=X*(Y-X@beta)[:,None]
 S=pd.DataFrame(U).groupby(d.GeoID.to_numpy()).sum().to_numpy()
 g=len(S)
 V=(g/(g-1))*((n-1)/(n-k))*B@S.T@S@B
 for name,c,se in zip(cols,beta,np.sqrt(V.diagonal())):
  w=t.ppf(.975,g-1)*se
  rows.append([x,y,kind,name,n,g,c,se,c-w,c+w,2*t.sf(abs(c/se),g-1)])
for x in ex:
 for y in ys:
  for kind in ['year_only','adjusted','interaction','unflagged']:
   model(D if kind!='unflagged' else D[~D[[x+'_flag',y+'_flag','poverty_flag','owner_flag']].any(axis=1)],x,y,kind)
R=pd.DataFrame(rows,columns='x y model term n clusters estimate se lo95 hi95 p'.split())
R.to_csv(out/'regressions.csv',index=False)
D['quartile']=D.groupby('year').renters.transform(lambda z:pd.qcut(z,4,labels=False)+1)
Q=D.groupby(['year','quartile'])[['renters']+ex+ys].mean()
Q['n']=D.groupby(['year','quartile']).size()
Q.to_csv(out/'renter_quartiles.csv')
L=[]
for x in ex+['renters']+ys:
 D[x+'_high']=D[x]>=D.groupby('year')[x].transform('quantile',q=.75)
for year,g in D.groupby('year'):
 for x in ex:
  for y in ys:
   h=g[g[x+'_high']&g[y+'_high']]
   L.append([year,x,y,spearmanr(g[x],g[y]).statistic,len(h),h.renters_high.sum(),h.GeoID.tolist()])
pd.DataFrame(L,columns=['year','x','y','spearman','both_high','also_high_renters','GeoIDs']).to_csv(out/'overlap.csv',index=False)
D['both']=D.leaks_high&D.ed5_17_high
D['repeat']=D.groupby('GeoID').both.transform('all')
D.to_csv(out/'classified.csv',index=False)
H=D[D.repeat]
H.to_csv(out/'persistent.csv',index=False)
print(H.groupby('year').renters.agg(['min','mean','max']))
print(Q.loc[(2017,4),'ed5_17']/Q.loc[(2017,1),'ed5_17'])
print(R.query("model=='unflagged' and x=='leaks' and term=='leaks'"))
geojson=json.loads((raw/'UHF42.geojson').read_text())
fig,axes=plt.subplots(1,2,figsize=(11,6.5))
fig.subplots_adjust(top=.79,bottom=.15,left=.035,right=.965,wspace=.02)
navy='#142D49'
for ax,(year,g) in zip(axes,D.groupby('year')):
 ax.set_title(str(year),fontsize=15,color=navy,fontweight='bold')
 ax.axis('off')
 ax.set_aspect(1.32)
 for feat in geojson['features']:
  if int(feat['properties']['GEOCODE'])==0: continue
  r=g[g.GeoID==int(feat['properties']['GEOCODE'])].iloc[0]
  shape=feat['geometry']
  for poly in ([shape['coordinates']] if shape['type']=='Polygon' else shape['coordinates']):
   for j,ring in enumerate(poly):
    ax.fill(*np.array(ring).T,fc='white' if j else '#993c24' if r['repeat'] else '#ecad48' if r.both else '#d7e1e8',ec='white',lw=.7)
fig.text(.05,.92,'Housing leaks and childhood asthma in New York City',size=21,weight='bold',color=navy)
fig.text(.05,.858,'Seven neighborhoods ranked in the top quarter for both reported leaks and asthma ED visits per 10,000 children ages 5–17 in both years.',size=10.4,color=navy)
for pos,c,label in zip([.05,.34,.66],['#993c24','#ecad48','#d7e1e8'],['Both indicators high in both years','Both high only in the year shown','Other neighborhoods']):
 fig.text(pos,.102,'■',color=c,size=15)
 fig.text(pos+.025,.105,label,size=10,color=navy)
fig.text(.05,.045,'NYC Health Environment & Health Data Portal  /  NYCHVS and SPARCS  /  42 UHF neighborhoods  /  Annual comparisons use the 75th percentile.',size=9,color=navy)
fig.savefig(out/'NYC_overlap.png',dpi=210)
import scipy
(root/'requirements.txt').write_text(''.join(f'{m.__name__}=={m.__version__}\n' for m in [np,pd,scipy,matplotlib]))
# Follow asthma visits without imputing missing housing survey waves.
T={z['TimePeriodID']:z['TimePeriod'] for z in read('TimePeriods')}
annual=[]
for var in ys+['visits5_17','visits0_4']:
 i,m=spec[var]
 a=pd.DataFrame(read(i))
 a['year']=pd.to_numeric(a.TimePeriodID.map(T),errors='coerce')
 a=a[(a.GeoType=='UHF42')&(a.MeasureID==m)&a.year.between(2014,2023)]
 annual.append(a.set_index(['GeoID','year']).Value.rename(var))
A=pd.concat(annual,axis=1).reset_index().merge(D.query('year==2017')[['GeoID','Name','quartile','repeat','leaks','poverty','renters']].rename(columns={v:v+'_2017' for v in ['quartile','leaks','poverty','renters']}),on='GeoID',validate='many_to_one')
assert len(A)==420 and not A.isna().any().any()
A.to_csv(out/'annual.csv',index=False)
print(A[['visits5_17','visits0_4']].sum())
for key in ['repeat','quartile_2017']:
 tab=A.groupby(['year',key])[ys].mean()
 tab.to_csv(out/(key+'_annual.csv'))
 print(tab.tail(4))
import re,subprocess,shutil
pdf=raw/'FY25.pdf'
url='https://www.nyc.gov/assets/hpd/downloads/pdfs/services/indoor-allergen-report-fy25.pdf'
if '--refresh' in sys.argv or not pdf.exists():pdf.write_bytes(urllib.request.urlopen(url).read())
if shutil.which('pdftotext'):
 subprocess.run(['pdftotext','-layout',str(pdf),str(pdf)+'.txt'],check=True)
page=Path(str(pdf)+'.txt').read_text().split('TABLE 1: COMPLAINTS RECEIVED')[1].split('Inspections')[0]
c=pd.DataFrame(index=range(2021,2026))
for label in ['Complaints Received','Mold','Roaches','Mice']:
 line=next(s for s in page.splitlines() if label in s)
 c[label]=[int(i.replace(',','')) for i in re.findall(r'[0-9]+,[0-9]{3}',line)]
assert (c.iloc[:,1:].sum(axis=1)==c.iloc[:,0]).all()
c.index.name='fiscal_year'
c.to_csv(out/'HPD_citywide.csv')
print(c,c.sum())
manifest.append([pdf.name,url,hashlib.sha256(pdf.read_bytes()).hexdigest()])
pd.DataFrame(manifest,columns=['file','URL','sha256']).to_csv(out/'sources.csv',index=False)
fig,ax=plt.subplots(1,2,figsize=(12,5))
fig.subplots_adjust(top=.74,bottom=.22,wspace=.26,left=.065,right=.965)
fig.text(.055,.9,'Childhood asthma and indoor allergen complaints in New York City',color=navy,fontsize=18,weight='bold')
colors=['#a34027','#185379','#328174']
for j,flag in enumerate([True,False]):
 z=A[A['repeat']==flag].groupby('year').ed5_17.mean()
 ax[0].plot(z.index,z,'o-',color=colors[j],label=['7 neighborhoods high in both years','Other 35 neighborhoods'][j])
ax[0].set_title('Asthma ED visits per 10,000 children ages 5–17',loc='left',color=navy)
ax[0].set_xticks([2014,2016,2018,2020,2022,2023])
ax[0].set_ylim(bottom=0)
bottom=np.zeros(5)
for j,key in enumerate(['Mold','Roaches','Mice']):
 ax[1].bar(c.index,c[key],bottom=bottom,label=key,color=colors[j],width=.65)
 bottom+=c[key].to_numpy()
ax[1].set_xticks(c.index,[f'FY{a%100}' for a in c.index])
ax[1].set_title('Citywide complaints received by HPD',loc='left',color=navy)
for a in ax:
 a.spines[['top','right','left']].set_visible(False)
 a.set_axisbelow(True)
 a.grid(axis='y',color='#dae3ee')
 a.legend(loc='upper center',bbox_to_anchor=(.5,-.1),frameon=False,ncol=3,fontsize=8)
fig.text(.055,.04,'Left  /  Equal-weight means by 2014 and 2017 leak and ED rankings.      Right  /  Separate fiscal-year totals. Complaints may repeat.',fontsize=10,color=navy)
fig.savefig(out/'NYC_trends.png',dpi=180)
