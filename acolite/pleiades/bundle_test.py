## def bundle_test
## finds if given directory is a Pléiades image bundle
## written by Quinten Vanhellemont, RBINS for the PONDER project
## 2016-06-29
## modifications: QV 2017-03-16 added nc metadata
##                QV 2017-03-23 new parser & changed method to support multiple scenes in same package
##                QV 2017-05-04 nc returns none lists
##                QV 2019-02-27 check pan file for tile
##                QV 2021-02-24 renamed from image_test removed nc option
##                QV 2022-10-21 dtype and dataset names are now indexed
##                QV 2022-11-07 added PNEO support
##                QV 2022-11-09 changed bundle-FS and MS-FS component parsing
##                2026-04-07 (QV) added file directory test, changed logic for tiles with individual meta files
##                2026-04-08 (QV) skip individual tile meta files
##                2026-07-30 (QV) moved up components
##                2026-12-08 (QV) added GEOSENSOR component, moved components up more

def bundle_test(file_, listpan=True):
    import os, sys, fnmatch
    from xml.dom import minidom

    if os.path.exists(file_):
        if os.path.isdir(file_):
            file = '{}'.format(file_)
        else:
            file = os.path.dirname(file_)
    else:
        return

    sensor=[]
    product=set()
    img_dir=[]
    xml_file=[]
    img_file=[]
    sub_file = []

    ## list to track image components
    components = []

    ## bundle metadata
    meta_matches = ['VOL_PHR.XML', 'SPOT_VOL.XML', 'VOL_PNEO.XML', 'MTD_TL.XML']
    for i, fname in enumerate(os.listdir(file)):
        fname_ = fname.upper()

        ## bundle metadata
        if any([fnmatch.fnmatch(fname_,mm) for mm in meta_matches]):
            xmldoc = minidom.parse('{}/{}'.format(file,fname))
            for t in xmldoc.getElementsByTagName('Component'):
                node = t.getElementsByTagName('COMPONENT_TITLE')
                if len(node) > 0: title = node[0].firstChild.nodeValue
                node = t.getElementsByTagName('COMPONENT_PATH')
                if len(node) > 0: path = node[0].attributes['href'].value
                tmp = title.split(' ')
                if tmp[0] not in ['SENSOR', 'ORTHO', 'SYSTEM_ORTHO', 'SYSTEM_SENSOR', 'GEOSENSOR']: continue
                dtype = tmp[1]
                dataset = tmp[2]
                components.append({'title':title,'path':path, 'type': dtype, 'dataset': dataset})

        ## image directories
        if fnmatch.fnmatch(fname_,'IMG*'):
            img = file+'/'+fname
            sub_file.append(fname)
            img_dir.append(img)
            split = fname.split('_')
            if len(split) == 2:
                sensor = None
                product.add(split[-1])
            elif 'PNEO' in split[-2]:
                sensor.append(split[-2])
                product.add(split[-1])
            else:
                sensor.append(split[1])
                product.add(split[2])

            for j, ffile in enumerate(os.listdir(img)):
                ffile_ = ffile.upper()
                if fnmatch.fnmatch(ffile_, 'DIM_'+'*.XML'): xml_file.append(img+'/'+ffile)
                if fnmatch.fnmatch(ffile_, 'IMG_'+'*.TIF'): img_file.append(img+'/'+ffile)
                if fnmatch.fnmatch(ffile_, 'IMG_'+'*.JP2'): img_file.append(img+'/'+ffile)

    if len(product) > 1:
        if ('P' in product) and ('MS' in product): ptype = 'bundle'
        if ('PAN' in product) and ('MS-FS' in product): ptype = 'bundle-FS'
    else:
        if ('PMS' in product): ptype = 'PMS'
        if ('MS' in product): ptype = 'MS'
        if ('MS-FS' in product): ptype = 'MS-FS'
        if ('DATA' in product): ptype = 'DATA'

    img_file.sort()
    xml_file.sort()

    imagefile = []
    metafile= []
    imagedataset = []
    panimagefile = []
    panmetafile = []

    imagefile = []
    metafile= []
    imagedataset = []
    panimagefile = []
    panmetafile = []

    if ptype in ['bundle', 'MS', 'bundle-FS', 'MS-FS']:
        if (ptype == 'bundle') | (ptype == 'MS'):
            img_match = '*IMG*MS*'
            xml_match = '*IMG*MS*.XML'
            img_match_pan = '*IMG*_P_*_{}.*'
            xml_match_pan = '*IMG*_P_*.XML'
        if (ptype == 'bundle-FS') | (ptype == 'MS-FS'):
            img_match = '*IMG*MS-FS*'
            xml_match = '*IMG*MS-FS*.XML'
            img_match_pan = '*IMG*_PAN_*_{}.*'
            xml_match_pan = '*IMG*_PAN_*.XML'

        for i, img in enumerate(img_file):
            sel_image = ''
            sel_meta = ''
            sel_dataset = ''
            sel_panimage = ''
            sel_panmeta = ''
            #print(img, img_match)

            if (fnmatch.fnmatch(img.upper(), img_match)):
                sf = img.split('/')[-2]
                md = [md for md in xml_file if (sf in md) & (fnmatch.fnmatch(md.upper(), xml_match))]

                ## we have metadata and image
                if (len(md) >= 1):
                    sel_image = img
                    sel_image_bn, sel_image_ext = os.path.splitext(os.path.basename(sel_image))
                    for m in md:
                        if m[-9:-7] == '_R': continue # ignore tile specific files (copied by user?)
                        sel_meta = '{}'.format(m)

                for component in components:
                    if sf == component['path'].split('/')[0]:
                        sel_dataset=component['dataset']

                ## find tile to determine proper pan file (this is not perfect)
                bn = os.path.basename(img)
                bn = bn[0:bn.find('.')]
                tile = bn.split('_')[-1]

                ## find matching pan
                for component in components:
                    if (component['dataset'] == sel_dataset) & (component['type'] in ['P', 'PAN']):
                        psf = component['path'].split('/')[0]
                        for pi, pimg in enumerate(img_file):
                            if (psf in pimg) & (fnmatch.fnmatch(pimg.upper(), img_match_pan.format(tile))):
                                pmd = [md for md in xml_file if (psf in md) & (fnmatch.fnmatch(md.upper(), xml_match_pan))]
                                if (len(pmd) == 1):
                                    sel_panimage=pimg
                                    sel_panmeta=pmd[0]

                imagefile.append(sel_image)
                metafile.append(sel_meta)
                imagedataset.append(sel_dataset)
                panimagefile.append(sel_panimage)
                panmetafile.append(sel_panmeta)

    if (ptype == 'PMS'):
        for i, sf in enumerate(sub_file):
            im = [im for im in img_file if (sf in im) & (fnmatch.fnmatch(im.upper(), '*IMG*PMS*'))]
            md = [md for md in xml_file if (sf in md) & (fnmatch.fnmatch(md.upper(), '*IMG*PMS*.XML'))]
            if (len(im) >= 0) & (len(md) == 1):
                imagefile+=im
                metafile+=[md[0]]*len(im)
                panimagefile+=['']*len(im)
                panmetafile+=['']*len(im)

    if (ptype == 'DATA'):
        print(sub_file)
        for i, sf in enumerate(sub_file):
            im = [im for im in img_file if (sf in im) & (fnmatch.fnmatch(im.upper(), '*IMG*'))]
            md = [md for md in xml_file if (sf in md) & (fnmatch.fnmatch(md.upper(), '*IMG*.XML'))]
            if (len(im) >= 0) & (len(md) == 1):
                imagefile+=im
                metafile+=[md[0]]*len(im)
                panimagefile+=['']*len(im)
                panmetafile+=['']*len(im)

    if (len(metafile) != 0) & (len(imagefile) != 0):
        if listpan:
             return(imagefile, metafile, panimagefile, panmetafile)
        else:
             return(imagefile, metafile)
    else:
        print('Directory '+file+' probably not a Pléiades image.')
        return()
