"""Query MAST CAOM for HST imaging of a target; print raw rows."""
import sys
from astroquery.mast import Observations
target, instr = sys.argv[1], sys.argv[2]
obs = Observations.query_criteria(coordinates=target, radius="0.25 deg", obs_collection="HST",
                                  instrument_name=instr, dataproduct_type="image")
cols=['obs_id','proposal_id','target_name','instrument_name','filters','t_min','t_exptime','s_ra','s_dec','calib_level']
obs=obs[cols]; obs.sort('t_min')
print(len(obs), 'rows')
obs.write(sys.argv[3], format='csv', overwrite=True)
obs.pprint(max_lines=-1, max_width=200)
