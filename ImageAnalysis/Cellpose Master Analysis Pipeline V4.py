# Cellpose Master Analysis Pipeline V4
from pathlib import Path
import logging
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from aicsimageio import AICSImage
from cellpose import models, core
from skimage.feature import blob_log
from skimage.measure import regionprops_table
from tifffile import imwrite

INPUT_DIR=r"raw_czi"
OUTPUT_DIR=r"results"
CELLPOSE_DIAMETER=60
MIN_SIGMA=1
MAX_SIGMA=4
PCNT_THRESHOLD=0.1
SAS6_THRESHOLD=0.1
CC10_THRESHOLD=30
USE_GPU=True

out=Path(OUTPUT_DIR)
masks_dir=out/'masks'
over=out/'overlays'
cell_dir=over/'Cellpose'; pcnt_dir=over/'PCNT'; sas6_dir=over/'SAS6'; cc10_dir=over/'CC10_Positive'; comb_dir=over/'Combined'
excel_dir=out/'excel'; log_dir=out/'logs'
for d in [masks_dir,cell_dir,pcnt_dir,sas6_dir,cc10_dir,comb_dir,excel_dir,log_dir]: d.mkdir(parents=True,exist_ok=True)

logging.basicConfig(filename=log_dir/'analysis.log',level=logging.INFO,format='%(asctime)s | %(levelname)s | %(message)s')
logging.info('Analysis started')
print('GPU:', core.use_gpu())
model=models.CellposeModel(gpu=USE_GPU,model_type='cyto3')
master=[]

for file in Path(INPUT_DIR).glob('*.czi'):
    try:
        logging.info(f'Processing {file.name}')
        data=AICSImage(str(file)).get_image_data('CZYX')
        pcnt,sas6,cc10,factin=data[0,0],data[1,0],data[2,0],data[3,0]
        result=model.eval(factin,diameter=CELLPOSE_DIAMETER)
        masks=result[0]
        imwrite(str(masks_dir/f'{file.stem}_masks.tif'),masks.astype(np.uint16))

        props=regionprops_table(masks,intensity_image=cc10,properties=['label','area','perimeter','eccentricity','mean_intensity','max_intensity'])
        df=pd.DataFrame(props)
        df.columns=['Cell_ID','Area','Perimeter','Eccentricity','CC10_Mean','CC10_Max']

        pcnt_counts={}; pcnt_tbl=[]
        for y,x,s in blob_log(pcnt,min_sigma=MIN_SIGMA,max_sigma=MAX_SIGMA,threshold=PCNT_THRESHOLD):
            y,x=int(round(y)),int(round(x))
            if 0<=y<masks.shape[0] and 0<=x<masks.shape[1]:
                cid=int(masks[y,x])
                if cid>0: pcnt_counts[cid]=pcnt_counts.get(cid,0)+1; pcnt_tbl.append([x,y,s,cid])

        sas6_counts={}; sas6_tbl=[]
        for y,x,s in blob_log(sas6,min_sigma=MIN_SIGMA,max_sigma=MAX_SIGMA,threshold=SAS6_THRESHOLD):
            y,x=int(round(y)),int(round(x))
            if 0<=y<masks.shape[0] and 0<=x<masks.shape[1]:
                cid=int(masks[y,x])
                if cid>0: sas6_counts[cid]=sas6_counts.get(cid,0)+1; sas6_tbl.append([x,y,s,cid])

        df['PCNT_Count']=df.Cell_ID.map(pcnt_counts).fillna(0).astype(int)
        df['SAS6_Count']=df.Cell_ID.map(sas6_counts).fillna(0).astype(int)
        df['CC10_Positive']=df.CC10_Mean>CC10_THRESHOLD
        pos=set(df.loc[df.CC10_Positive,'Cell_ID'])

        fig=plt.figure(figsize=(10,10)); plt.imshow(factin,cmap='gray'); plt.contour(masks,colors='red',linewidths=.2); plt.axis('off'); plt.savefig(cell_dir/f'{file.stem}_Cellpose.png',bbox_inches='tight'); plt.close(fig)
        fig=plt.figure(figsize=(10,10)); plt.imshow(pcnt,cmap='gray'); [plt.plot(x,y,'ro',ms=2) for x,y,s,c in pcnt_tbl]; plt.contour(masks,colors='cyan',linewidths=.2); plt.axis('off'); plt.savefig(pcnt_dir/f'{file.stem}_PCNT.png',bbox_inches='tight'); plt.close(fig)
        fig=plt.figure(figsize=(10,10)); plt.imshow(sas6,cmap='gray'); [plt.plot(x,y,'yo',ms=2) for x,y,s,c in sas6_tbl]; plt.contour(masks,colors='cyan',linewidths=.2); plt.axis('off'); plt.savefig(sas6_dir/f'{file.stem}_SAS6.png',bbox_inches='tight'); plt.close(fig)
        fig=plt.figure(figsize=(10,10)); plt.imshow(cc10,cmap='gray'); [plt.contour(masks==cid,colors='lime',linewidths=.4) for cid in pos]; plt.axis('off'); plt.savefig(cc10_dir/f'{file.stem}_CC10_Positive.png',bbox_inches='tight'); plt.close(fig)
        fig=plt.figure(figsize=(10,10)); plt.imshow(factin,cmap='gray'); plt.contour(masks,colors='cyan',linewidths=.2); [plt.plot(x,y,'ro',ms=1.5) for x,y,s,c in pcnt_tbl]; [plt.plot(x,y,'yo',ms=1.5) for x,y,s,c in sas6_tbl]; [plt.contour(masks==cid,colors='lime',linewidths=.3) for cid in pos]; plt.axis('off'); plt.savefig(comb_dir/f'{file.stem}_Combined_QC.png',bbox_inches='tight'); plt.close(fig)

        summary=pd.DataFrame({'Image':[file.name],'Cells':[len(df)],'CC10_Positive_Cells':[int(df.CC10_Positive.sum())],'Total_PCNT':[int(df.PCNT_Count.sum())],'Total_SAS6':[int(df.SAS6_Count.sum())]})
        with pd.ExcelWriter(excel_dir/f'{file.stem}_analysis.xlsx',engine='openpyxl') as w:
            df.to_excel(w,sheet_name='Cell_Results',index=False)
            summary.to_excel(w,sheet_name='Image_Summary',index=False)
            pd.DataFrame(pcnt_tbl,columns=['X','Y','Sigma','Cell_ID']).to_excel(w,sheet_name='PCNT_Puncta',index=False)
            pd.DataFrame(sas6_tbl,columns=['X','Y','Sigma','Cell_ID']).to_excel(w,sheet_name='SAS6_Puncta',index=False)
        master.append(summary)
        logging.info(f'{file.name}: cells={len(df)} pcnt={len(pcnt_tbl)} sas6={len(sas6_tbl)} cc10pos={len(pos)}')
    except Exception as e:
        logging.exception(f'Failed {file.name}: {e}')

if master:
    pd.concat(master,ignore_index=True).to_excel(out/'Master_Summary.xlsx',index=False)
logging.info('Analysis complete')
print('Analysis complete')
