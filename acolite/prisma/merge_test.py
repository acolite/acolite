## def prisma.merge_test
## finds out whether PRISMA images can be merged, and how to subset if the limit is specified
##
## written by Quinten Vanhellemont, RBINS
## 2026-12-24
## modifications:

def merge_test(bundles, limit = None, max_time_diff_sec = 5):
    import os, h5py, dateutil.parser
    import numpy as np
    import acolite as ac

    image_ids = []
    start_times = []
    stop_times = []
    for bi, bundle in enumerate(bundles):
        h5_gatts = ac.prisma.attributes(bundle)
        image_ids.append(h5_gatts['Image_ID'])
        start_times.append(dateutil.parser.parse(h5_gatts['Product_StartTime'].decode()))
        stop_times.append(dateutil.parser.parse(h5_gatts['Product_StopTime'].decode()))

    start_times = np.asarray(start_times)
    stop_times = np.asarray(stop_times)

    ## sort bundles based on start_times
    sort_bundles = np.argsort(start_times)
    diff_sec = np.asarray([(start_times[sort_bundles][c]-start_times[sort_bundles][c+1]).total_seconds() for c in range(len(bundles)-1)])
    merge = True
    if any(np.abs(diff_sec)>max_time_diff_sec):
        print('Products can not be merged, time difference greater than {:.1f} sec:'.format(max_time_diff_sec))
        print('Time difference: '+', '.join([str(v) for v in diff_sec]))
        print('Bundles: '+', '.join(bundles))
        merge = False

    ## do merging
    if merge:
        bundles = [bundles[bi] for bi in sort_bundles]
        data_shapes = []

        for bi, bundle in enumerate(bundles):
            bn = os.path.basename(bundle)

            src = 'HCO' ## coregistered radiance cube
            mask_value = 65535 ## mask for L1G format

            l1g = ('PRS_L1G_STD_OFFL_' in bn) | ('PRS_L1G2_STD_OFFL_' in bn)
            if l1g:
                lat_key = 'Latitude'
                lon_key = 'Longitude'
            else:
                lat_key = 'Latitude_SWIR'
                lon_key = 'Longitude_SWIR'

            ## read geolocation
            with h5py.File(bundle, mode = 'r') as f:
                lat = f['HDFEOS']['SWATHS']['PRS_L1_{}'.format(src)]['Geolocation Fields'][lat_key][:]
                lon = f['HDFEOS']['SWATHS']['PRS_L1_{}'.format(src)]['Geolocation Fields'][lon_key][:]
                lat[lat >= mask_value] = np.nan
                lon[lon >= mask_value] = np.nan

            data_shape = lat.shape
            data_shapes.append(data_shape[0])

            if bi == 0:
                scene_offsets = [0]
                scene_index_merged = np.zeros(data_shape, dtype=int)
                lat_merged = lat * 1.0
                lon_merged = lon * 1.0
            else: ## hstack data as they are rotated and flipped
                scene_offsets += [data_shapes[-2]]
                scene_index_merged = np.hstack((scene_index_merged, np.zeros(data_shape, dtype=int)+bi))
                lat_merged = np.hstack((lat_merged, lat))
                lon_merged = np.hstack((lon_merged, lon))

        data_shape_merged = lat_merged.shape

        ## do subsetting if limit is given
        if limit:
            sub = ac.shared.geolocation_sub(lat_merged, lon_merged, limit)

            if sub is not None:
                print(sub)
                print(data_shape_merged)
                ## limit to merged data extents
                if sub[0] < 0: sub[0] = 0
                if sub[1] < 0: sub[1] = 0
                if sub[1] + sub[3] > data_shape_merged[0]:
                   sub[3] = data_shape_merged[0]-sub[1]
                if sub[0] + sub[2] > data_shape_merged[1]:
                   sub[2] = data_shape_merged[1]-sub[0]

                ## subset in merged scene
                scene_index_merged_sub = np.zeros(data_shape_merged) * np.nan
                scene_index_merged_sub[sub[1]:sub[1]+sub[3], sub[0]:sub[0]+sub[2]] = scene_index_merged[sub[1]:sub[1]+sub[3], sub[0]:sub[0]+sub[2]]
                scene_index_merged = scene_index_merged_sub * 1.0
                scene_index_merged_sub = None
            else:
                print('Limit not in scenes: ', limit)
                print('Bundles: '+', '.join(bundles))
                return
        else:
            sub = None

        ## get the subset, and target in the new array for each scene
        crop_in = []
        crop_out = []
        sort_bundles_out = []
        for bi, bundle in enumerate(bundles):
            ## index range in input bundle
            si = np.where(scene_index_merged == bi)
            if len(si[0]) == 0: continue ## if bundle does not cover limit
            sort_bundles_out.append(sort_bundles[bi])

            cropi = si[1][0]-scene_offsets[bi], si[1][-1]+1-scene_offsets[bi]+1, si[0][0], si[0][-1] ## for hstacked data
            crop_in.append(cropi)

            ## index range in output region
            if sub is None:
                so = np.where(scene_index_merged  == bi)
            else:
                so = np.where(scene_index_merged[sub[1]:sub[1]+sub[3], sub[0]:sub[0]+sub[2]] == bi)
            so = so[1][0], so[1][-1]+1, so[0][0], so[0][-1]+1,  ## for array subsetting
            crop_out.append(so)

        lat_merged = None
        lon_merged = None
        return(sub, data_shape_merged, sort_bundles_out, crop_in, crop_out)
    else:
       return
