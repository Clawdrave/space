"""Galaxy Zoo DESI morphology + external columns, column-projected from the public mirror
(Smith42/galaxies_metadata) of Zenodo 8360385. No winding-direction information exists in it."""
import pyarrow.parquet as pq, pyarrow as pa, fsspec, time
from common import *
cols=['dr8_id','ra','dec','smooth-or-featured_featured-or-disk_fraction','smooth-or-featured_artifact_fraction',
'disk-edge-on_no_fraction','has-spiral-arms_yes_fraction','merging_none_fraction','spiral-winding_tight_fraction',
'spiral-winding_loose_fraction','spiral-arm-count_2_fraction','est_petro_th50','mag_r_desi','mag_g_desi','mag_z_desi',
'petro_ba50','sersic_ba','redshift','spec_z','photo_z','photo_zerr','redshift_nsa','redshift_ossy','mag_abs_r_photoz']
base='https://huggingface.co/datasets/Smith42/galaxies_metadata/resolve/main/data/'
fs=fsspec.filesystem('http',block_size=2**22); out=[]
for s in ['train','test','validation']:
    f=pq.ParquetFile(fs.open(base+s+'.parquet'),pre_buffer=True)
    for i in range(f.metadata.num_row_groups):
        t=time.time(); tb=f.read_row_group(i,columns=cols).select(cols); out.append(tb.replace_schema_metadata(None)); print(s,i,tb.num_rows,round(time.time()-t,1),'s',flush=True)
t=pa.concat_tables(out,promote_options='default'); pq.write_table(t,D('gzdesi','gzdesi_slim.parquet')); print('rows',t.num_rows)
