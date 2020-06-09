import time
import xml.etree.ElementTree as CET
import xml.dom.minidom as MDM
import json
import pandas as PD
from Bio import Entrez
import math

def pretty_print(elem):
    mxml = MDM.parseString(CET.tostring(elem))
    return mxml.toprettyxml()


def download_metadata_from_ids(id_file, outpfx):
    #rtex=[]
    nbatch = 5000
    print("Files : ", id_file)
    Entrez.tool = "SRA_META_DOWNLOAD"
    Entrez.email = "sriram.pc@gmail.com"
    xids = []
    with open(id_file, 'r') as idf:
        xids = [line.strip() for line in idf]
    idx = 1
    while xids: #len(xids) > 0:
        out_file = "{}_sra_{}.xml".format(outpfx, idx)
        print("No. Ids Remaining : {}".format(len(xids)))
        rids = xids if len(xids) <= nbatch else xids[:nbatch]
        fetch_handle = Entrez.efetch(
            db="sra", retmode="xml",
            api_key='e7bc2d4bd6275ffef047080e3501b40ee608',
            id=",".join(rids)
        )
        fetch_data = fetch_handle.read()
        fetch_handle.close()
        print("Fetch {} Size : {}; Outfile : {}".format(idx, len(fetch_data),
                                                        out_file))
        out_handle = open(out_file, "w")
        out_handle.write(fetch_data)
        out_handle.close()
        time.sleep(2)
        xids = [] if len(xids) <= nbatch else xids[nbatch:]
        idx += 1

def download_metadata_from_summary(xml_files, outpfx=None):
    #rtex=[]
    print("Files : ", ",".join(xml_files))
    Entrez.tool = "SRA_META_DOWNLOAD"
    Entrez.email = "sriram.pc@gmail.com"
    idx = 1
    #nbatch=4000
    for xfn in xml_files:
        out_file = xfn.replace("summary", "sra")
        if outpfx is not None:
            out_file = "{}_summary_{}.xml".format(outpfx, idx)
        btree = CET.parse(xfn)
        xroot = btree.getroot()
        xids = [ds.find('Id').text for ds in xroot]
        print(xids[0])
        #xids=xids[(nbatch+1):]
        print("Loaded File : {}; No. Ids : {}".format(xfn, len(xids)))
        fetch_handle = Entrez.efetch(
            db="sra", retmode="xml",
            api_key='e7bc2d4bd6275ffef047080e3501b40ee608',
            id=",".join(xids)
        )
        fetch_data = fetch_handle.read()
        fetch_handle.close()
        print("Fetch {} Size : {}; Outfile : {}".format(xfn, len(fetch_data),
                                                        out_file))
        out_handle = open(out_file, "w")
        out_handle.write(fetch_data)
        out_handle.close()
        time.sleep(15)
        idx += 1

def download_sra_summary(search_terms, outpfx):
    print("QRY: ", search_terms)
    Entrez.tool = "SRA_META_DOWNLOAD"
    Entrez.email = "sriram.pc@gmail.com"
    search_results = Entrez.read(Entrez.esearch(
        db="sra", term=search_terms, usehistory="y",
        api_key='e7bc2d4bd6275ffef047080e3501b40ee608'
    ))
    hit_count = int(search_results["Count"])
    print("Found %i results " % hit_count)
    idx = 1
    ndownloaded = 0
    nbatch = 5000
    while ndownloaded < hit_count:
        nstart = ndownloaded + 1
        nendmax = ndownloaded + nbatch
        print("Downloaded {} Batch {}; Start {} End {}".format(
            ndownloaded, nbatch, nstart, nendmax))
        fetch_handle = Entrez.esummary(
            db="sra", retmode="xml",
            api_key='e7bc2d4bd6275ffef047080e3501b40ee608',
            retstart=nstart, retmax=nendmax,
            webenv=search_results["WebEnv"],
            query_key=search_results["QueryKey"]
        )
        fetch_data = fetch_handle.read()
        fetch_handle.close()
        print("Fetch {} Size : {}".format(idx, len(fetch_data)))
        out_handle = open("{}_summary_{}.xml".format(outpfx, str(idx)), "w")
        out_handle.write(fetch_data)
        out_handle.close()
        time.sleep(2)
        ndownloaded += nbatch
        idx += 1



def download_sra_metadata(search_terms, outpfx, write_search_results=False):
    print("QRY: ", search_terms)
    Entrez.tool = "SRA_META_DOWNLOAD"
    Entrez.email = "sriram.pc@gmail.com"
    search_results = Entrez.read(Entrez.esearch(
        db="sra",
        api_key='e7bc2d4bd6275ffef047080e3501b40ee608',
        term=search_terms,
        usehistory="y"
    ))
    hit_count = int(search_results["Count"])
    print("Found %i results " % hit_count)
    if write_search_results is True:
        json_file = outpfx + ".json"
        with open(json_file, 'w') as jsnf:
            json.dump(search_results, jsnf)
    idx = 1
    ndownloaded = 0
    nbatch = 5000
    while ndownloaded < hit_count:
        fetch_handle = Entrez.efetch(
            db="sra", rettype="xml", retmode="xml",
            api_key='e7bc2d4bd6275ffef047080e3501b40ee608',
            retstart=(ndownloaded+1), retmax=(ndownloaded + nbatch),
            webenv=search_results["WebEnv"],
            query_key=search_results["QueryKey"]
        )
        fetch_data = fetch_handle.read()
        fetch_handle.close()
        print("Fetch {} Size : {}".format(idx, len(fetch_data)))
        out_handle = open(outpfx + "_" + str(idx) + ".xml", "w")
        out_handle.write(fetch_data)
        out_handle.close()
        time.sleep(15)
        ndownloaded += nbatch
        idx += 1


def print_prj_elt(prj_elem):
    xpt = prj_elem.find('EXPERIMENT')
    #print pretty_print(xpt)
    print(xpt.get("accession"))
    print(xpt.get("alias"))
    print(xpt.find("TITLE").text)
    print(xpt.find("DESIGN").find("DESIGN_DESCRIPTION").text)
    print(xpt.find("DESIGN").find("LIBRARY_DESCRIPTOR").find("LIBRARY_NAME").text)
    print(xpt.find("DESIGN").find("LIBRARY_DESCRIPTOR").find("LIBRARY_STRATEGY").text)
    print(xpt.find("DESIGN").find("LIBRARY_DESCRIPTOR").find("LIBRARY_SOURCE").text)
    print(xpt.find("DESIGN").find("LIBRARY_DESCRIPTOR").find("LIBRARY_SELECTION").text)
    print(xpt.find("DESIGN").find("LIBRARY_DESCRIPTOR").find("LIBRARY_CONSTRUCTION_PROTOCOL").text)
    print(xpt.find('PLATFORM'))
    plt = list(xpt.find('PLATFORM'))
    print(plt[0].tag)
    print(plt[0].find('INSTRUMENT_MODEL').text)
    subm = prj_elem.find('SUBMISSION')
    #print pretty_print(subm)
    print(subm.find('IDENTIFIERS').find('PRIMARY_ID').text)
    #print subm.find('IDENTIFIERS').find('EXTERNAL_ID').text
    print(subm.find('TITLE').text)
    #
    sdy = prj_elem.find('STUDY')
    #print pretty_print(sdy)
    print(sdy.get('accession'))
    print(sdy.find('IDENTIFIERS').find('PRIMARY_ID').text)
    print(sdy.find('IDENTIFIERS').find('EXTERNAL_ID').text)
    print(sdy.find('IDENTIFIERS').find('SUBMITTER_ID').text)
    print(sdy.find('DESCRIPTOR').find('STUDY_TITLE').text)
    print(sdy.find('DESCRIPTOR').find('STUDY_ABSTRACT').text)
    print(sdy.find('DESCRIPTOR').find('STUDY_TYPE').text)
    print(sdy.find('DESCRIPTOR').find('STUDY_TYPE').get('existing_study_type'))
    print(sdy.find('DESCRIPTOR').find('STUDY_DESCRIPTION').text)
    #
    rset = prj_elem.find('RUN_SET')
    #print pretty_print(rset)
    for rnx in rset.findall('RUN'):
        print(rnx.get('accession'))
        print(rnx.find('Statistics').get('nspots'))
        print(rnx.find('Bases').get('count'))
    #
    smp = prj_elem.find('SAMPLE')
    #print pretty_print(smp)
    print(smp.get('accession'))
    print(smp.find('IDENTIFIERS').find('PRIMARY_ID').text)
    print(smp.find('IDENTIFIERS').find('EXTERNAL_ID').text)
    print(smp.find('IDENTIFIERS').find('SUBMITTER_ID').text)
    print(smp.find('TITLE').text)
    print(smp.find('SAMPLE_NAME').find('SCIENTIFIC_NAME').text)
    print(smp.find('SAMPLE_NAME').find('COMMON_NAME').text)
    for xattr in smp.find('SAMPLE_ATTRIBUTES'):
        print(xattr.find('TAG').text, ": ", xattr.find('VALUE').text)

def parse_sample_attributes(sattrs, prj_data):
    
    ecotype_list = [
        'background',
        'background cultivar',
        'background ecotype',
        'background strain',
        'Cultivar',
        'cultivar/background',
        'ecotype',
        'Ecotype',
        'ecotype of arabidopsis thaliana',
        'ecotype/background',
        'ecotype/cultivar',
        'genetic background ecotype',
        'host ecotype',
        'strain',
        'strain/ecotype background',
        'strain/ecotype',
        'wild-type'
    ]
    tissue_list = [
        'cell/tissue subtype',
        'cell_type',
        'tissue',
        'Tissue',
        'tissue age',
        'tissue compartment',
        'tissue source',
        'tissue subtype',
        'tissue type',
        'tissue/cell type',
        'tissue_type',
        'tissues',
        'tissus',
        'organism part'
    ]
    stage_list = [
        'age',
        'Age',
        'dev-stage',
        'dev_stage',
        'developemental stage',
        'development stage',
        'developmental satge',
        'developmental stage',
        'developmental stages',
        'growth stage',
        'plant developmental stage',
        'seedling age',
        'leaf age',
        'leaf number/age',
        'sample source'
    ]
    stress_list = [
        'bacteria',
        'bacteria presence',
        'environmental stress',
        'fungal isolate',
        'growth condition',
        'Growth condition',
        'growth conditions',
        'pathogen',
        'pathogen strain',
        'stress',
        'stress conditions',
        'stress_protocol',
        'type of stress',
        'viral infection',
        'virulence',
        'virus'
    ]
    treatment_list = [
        'treament',
        'treated with',
        'treatment',
        'Treatment',
        'treatment time',
        'treatment time point',
        'treatment/conditions',
        'treatments',
        'Sample_condition',
        'growth condition',
        'Growth condition',
        'growth conditions',
        'condition'
    ]

    eco = None
    tissue = None
    stage = None
    stress = None
    treat = None
    if sattrs is not None:
        for tgn in sattrs:
            tg0 = tgn.find('TAG')
            tg0t = tg0.text if tg0 is not None else ''
            tg1 = tgn.find('VALUE')
            tg1t = tg1.text if tg1 is not None else None
            
            if tg0t in ecotype_list:
                eco = tg1t if eco is None else eco + ";" + tg1t
            elif tg0t in tissue_list:
                tissue = tg1t if tissue is None else tissue + ";" + tg1t
            elif tg0t in stage_list:
                stage = tg1t if stage is None else stage + ";" + tg1t
            elif tg0t in stress_list:
                stress = tg1t if stress is None else stress + ";" + tg1t
            elif tg0t in treatment_list:
                treat = tg1t if treat is None else treat + ";" + tg1t

    prj_data['Sample.Ecotype'] = eco if eco is not None else 'NA'
    prj_data['Sample.Tissue'] = tissue if tissue is not None else 'NA'
    prj_data['Sample.Stage'] = stage if stage is not None else 'NA'
    prj_data["Sample.Stress"] = stress if stress is not None else 'NA'
    prj_data["Sample.Treatment"] = treat if treat is not None else 'NA'
    



def project_info(prj_elem):
    prj_data = {}
    #
    # Study / Project
    #
    sdy = prj_elem.find('STUDY')
    #print pretty_print(sdy)
    prj_data["Project.Accession"] = sdy.get('accession')
    sdyid = sdy.find('IDENTIFIERS')
    if sdyid is not None:
        spid = sdyid.find('PRIMARY_ID')
        prj_data["Project.PrimID"] = spid.text if spid is not None else ""
        seid = sdyid.find('EXTERNAL_ID')
        prj_data["Project.ExtID"] = seid.text if seid is not None else ""
        sbid = sdyid.find('SUBMITTER_ID')
        prj_data["Project.SubmitID"] = sbid.text if sbid is not None else ""
    else:
        prj_data["Project.PrimID"] = ""
        prj_data["Project.ExternalID"] = ""
        prj_data["Project.SubmitID"] = ""
    sdesc = sdy.find('DESCRIPTOR')
    if sdesc is not None:
        stitle = sdesc.find('STUDY_TITLE')
        prj_data["Project.Title"] = stitle.text if stitle is not None else ""
        sabs = sdesc.find('STUDY_ABSTRACT')
        sddesc = sdesc.find('STUDY_DESCRIPTION')
        sabst = sabs.text if sabs is not None else ""
        sddesct = sddesc.text if sddesc is not None else ""
        if (sabst is None) and (sddesct is None):
            prj_data["Project.Description"] = ""
        elif sabst is None:
            prj_data["Project.Description"] = sddesct if sddesct is not None else ""
        elif sddesct is None:
            prj_data["Project.Description"] = sabst if sabst is not None else ""
        elif (len(sabst) is 0) or (sabst in sddesct):
            prj_data["Project.Description"] = sddesct
        elif (len(sddesct) is 0) or (sddesct in sabst):
            prj_data["Project.Description"] = sabst
        elif sabst == sddesct:
            prj_data["Project.Description"] = sabst
        else:
            prj_data["Project.Description"] = "Abstract : " + sabst + "Description : " + sddesct
        stype = sdesc.find('STUDY_TYPE')
        prj_data["Project.Type"] = stype.get('existing_study_type')
    else:
        prj_data["Project.Title"] = ""
        prj_data["Project.Description"] = ""
        prj_data["Project.Type"] = ""
    #
    # Experiment
    #
    xpt = prj_elem.find('EXPERIMENT')
    #print pretty_print(xpt)
    prj_data["Experiment.Accession"] = xpt.get("accession")
    prj_data["Experiment.Alias"] = xpt.get("alias")
    prj_data["Experiment.Title"] = xpt.find("TITLE").text
    dsg = xpt.find("DESIGN")
    if dsg is not None:
        ddesc = dsg.find("DESIGN_DESCRIPTION")
        prj_data["Experiment.Design"] = ddesc.text if ddesc is not None else ""
        ldesc = dsg.find("LIBRARY_DESCRIPTOR")
        if ldesc is not None:
            lnm = ldesc.find("LIBRARY_NAME")
            prj_data["Experiment.Lib.Name"] = lnm.text if lnm is not None else ""
            lstgy = ldesc.find("LIBRARY_STRATEGY")
            prj_data["Experiment.Lib.Strategy"] = lstgy.text if lstgy is not None else ""
            lsrc = ldesc.find("LIBRARY_SOURCE")
            prj_data["Experiment.Lib.Source"] = lsrc.text if lsrc is not None else ""
            lsel = ldesc.find("LIBRARY_SELECTION")
            prj_data["Experiment.Lib.Select"] = lsel.text if lsel is not None else ""
            lprot = ldesc.find("LIBRARY_CONSTRUCTION_PROTOCOL")
            prj_data["Experiment.Lib.Protocol"] = lprot.text if lprot is not None else ""
            llayout = list(ldesc.find("LIBRARY_LAYOUT"))
            prj_data["Experiment.Lib.Layout"] = llayout[0].tag
        else:
            prj_data["Experiment.Lib.Name"] = ""
            prj_data["Experiment.Lib.Strategy"] = ""
            prj_data["Experiment.Lib.Source"] = ""
            prj_data["Experiment.Lib.Select"] = ""
            prj_data["Experiment.Lib.Protocol"] = ""
            prj_data["Experiment.Lib.Layout"] = ""
    else:
        prj_data["Experiment.Design"] = ""
        prj_data["Experiment.Lib.Name"] = ""
        prj_data["Experiment.Lib.Strategy"] = ""
        prj_data["Experiment.Lib.Source"] = ""
        prj_data["Experiment.Lib.Select"] = ""
        prj_data["Experiment.Lib.Protocol"] = ""
        prj_data["Experiment.Lib.Layout"] = ""
    #print xpt.find('PLATFORM')
    plt = list(xpt.find('PLATFORM'))
    prj_data["Experiment.Platform"] = plt[0].tag
    prj_data["Experiment.Instrument"] = plt[0].find('INSTRUMENT_MODEL').text
    #
    # Sample
    #
    smp = prj_elem.find('SAMPLE')
    #print pretty_print(smp)
    prj_data["Sample.Accession"] = smp.get('accession') if smp is not None else ""
    # print smp.find('IDENTIFIERS').find('PRIMARY_ID').text
    # print smp.find('IDENTIFIERS').find('EXTERNAL_ID').text
    # print smp.find('IDENTIFIERS').find('SUBMITTER_ID').text
    samptx = smp.find('TITLE') if smp is not None else None
    prj_data["Sample.Title"] = samptx.text if samptx is not None else ""
    if smp is None:
        prj_data["Sample.Organism"] = "NA"
    else:
        if smp.find('SAMPLE_NAME').find('SCIENTIFIC_NAME') is None:
            #print pretty_print(smp)
            taxonid = smp.find('SAMPLE_NAME').find('TAXON_ID').text
            if taxonid == '3702':
                prj_data["Sample.Organism"] = "Arabidopsis thaliana"
            elif taxonid == '4932':
                prj_data['Sample.Organism'] = 'Saccharomyces cerevisiae'
            elif taxonid == '9606':
                prj_data['Sample.Organism'] = "Homo sapiens"
            elif taxonid == '7227':
                prj_data['Sample.Organism'] = "Drosophila melanogaster"
            elif taxonid == '6239':
                prj_data['Sample.Organism'] = "Caenorhabditis elegans"
            elif taxonid == '39946':
                prj_data['Sample.Organism'] = "Oryza sativa subsp. indica"
            elif taxonid == '39947':
                prj_data['Sample.Organism'] = "Oryza sativa subsp. japonica"
            elif taxonid == '10090':
                prj_data['Sample.Organism'] = "Mus musculus"
            elif taxonid == '10091':
                prj_data['Sample.Organism'] = "Mus musculus castaneus"
            elif taxonid == '10092':
                prj_data['Sample.Organism'] = "Mus musculus domesticus"
            else:
                raise  ValueError("No mapping found for taxon with id: " + taxonid)
        else:
            prj_data["Sample.Organism"] = smp.find('SAMPLE_NAME').find('SCIENTIFIC_NAME').text
    # print smp.find('SAMPLE_NAME').find('COMMON_NAME').text

    #
    # sample attributes
    #
    sattrs = smp.find('SAMPLE_ATTRIBUTES') if smp is not None else None
    sattx = []
    if sattrs is not None:
        for tgn in sattrs:
            tg0 = tgn.find('TAG')
            tg1 = tgn.find('VALUE')
            if tg0 is None:
                print(pretty_print(tgn))
            tg2 = tg1.text if tg1 is not None else ""
            tg3 = tg0.text if tg0.text is not None else "" + " : " + tg2 if tg2 is not None else ""
            sattx.append(tg3)
    prj_data["Sample.Attributes"] = " || ".join(sattx)
    # Specific Columns.
    parse_sample_attributes(sattrs, prj_data)

    #
    # Runs
    #
    rset = prj_elem.find('RUN_SET')
    rsruns = rset.findall('RUN') if rset is not None else []
    #print pretty_print(rset)
    raccs = []
    rspots = []
    rcounts = []
    rlengths = []
    rstddevs = []
    rchanged = []   # if rlengths1 or rlengths2 is not 0 and rlengths was 0, or if "variable"
    rlengths1 = []
    rstddevs1 = []
    rlengths2 = []
    rstddevs2 = []
    for rnx in rsruns:
        raccs.append(rnx.get('accession'))
        rstats = rnx.find('Statistics')
        rdbs = rnx.find('Databases')
        if rnx.get('total_spots') is not None:
            nreads = rnx.get('total_spots')
        elif rstats is not None and rstats.get('nspots') is not None:
            nreads = rstats.get('nspots')
        elif rdbs is not None:
            dbx = rdbs.findall('Database')
            r0 = 0
            for db0 in dbx:
                #pretty_print(db)
                x0 = db0.find('Table').find('Statistics').find('Rows')
                r0 = r0 + int(x0.get('count'))
            nreads = str(r0) if r0 > 0 else None
        else:
            nreads = "0"
        # Bases
        rbases = rnx.find('Bases')
        if rnx.get('total_bases') is not None:
            nbases = rnx.get('total_bases')
        elif rbases is not None and rbases.get('count') is not None:
            nbases = rbases.get('count')
        else:
            nbases = "0"

        # original length and stddev
        if rstats is not None and rstats.find('Read') is not None and rstats.find('Read').get('average') is not None:
            nlength = rstats.find('Read').get('average')
            nstddev = rstats.find('Read').get('stdev')
        else:
            nlength = "0"
            nstddev = "0"


        nlength1 = "N/A"
        nstddev1 = "N/A"
        nlength2 = "N/A"
        nstddev2 = "N/A"
        lenmax = 0
        if rstats is not None:
            nrstr = rstats.get("nreads")
            nr = 0
            if nrstr is not None:
                if nrstr == "variable":
                    nlength1 = "var"
                    nstddev1 = "var"
                    nlength2 = "var"
                    nstddev2 = "var"
                    lenmax = 1
                else:
                    reads = rstats.findall('Read')
                    if nrstr == "1":
                        rd = reads[0]
                        if rd.get('average') is not None:
                            nlength1 = rd.get('average')
                            nstddev1 = rd.get('stdev')
                            lenmax = float(nlength1)
                    elif nrstr == "2":
                        rd = reads[0]
                        if rd.get('average') is not None:
                            nlength1 = rd.get('average')
                            nstddev1 = rd.get('stdev')
                            lenmax = float(nlength1)
                        rd = reads[1]
                        if rd.get('average') is not None:
                            nlength2 = rd.get('average')
                            nstddev2 = rd.get('stdev')
                            lenmax = max([float(nlength1), float(nlength2)])

        # first get the max.
        if nlength != "0" and lenmax == 0:
            nchanged = "2"
        elif round(abs(float(nlength) - lenmax)) > 0:
            nchanged = "1"
        else:
            nchanged = "0"
        
        rspots.append(nreads)
        rcounts.append(nbases)
        rlengths.append(nlength)
        rstddevs.append(nstddev)
        rchanged.append(nchanged)
        rlengths1.append(nlength1)
        rstddevs1.append(nstddev1)
        rlengths2.append(nlength2)
        rstddevs2.append(nstddev2)

    if rspots and any(x is None for x in rspots):
        print("RS : ", rspots)
        print(pretty_print(rset))
    if rspots and any(x == '' for x in rspots):
        print("RB 0 : ", prj_data["Experiment.Accession"])
        print(pretty_print(rset))
    if rcounts and any(x is None for x in rcounts):
        print("RS : ", rcounts)
        print(pretty_print(rset))
    if rcounts and any(x == '' for x in rcounts):
        print("RS 0 : ", prj_data["Experiment.Accession"])
        print(pretty_print(rset))
    if rlengths and any(x == '' for x in rlengths):
        print("RL 0 : ", prj_data["Experiment.Accession"])
        print(pretty_print(rset))
    if rlengths and any(x is None for x in rlengths):
        print("RL 0 : ", rlengths)
        print(pretty_print(rset))
    if rstddevs and any(x == '' for x in rstddevs):
        print("RSD 0 : ", prj_data["Experiment.Accession"])
        print(pretty_print(rset))
    if rstddevs and any(x is None for x in rstddevs):
        print("RSD 0 : ", rstddevs)
        print(pretty_print(rset))
    # if rlengths2 and any(x == '' for x in rlengths2):
    #     print("RL 1 : ", prj_data["Experiment.Accession"])
    #     print(pretty_print(rset))
    # if rlengths2 and any(x is None for x in rlengths2):
    #     print("RL 1 : ", rlengths2)
    #     print(pretty_print(rset))
    # if rstddevs2 and any(x == '' for x in rstddevs2):
    #     print("RSD 1 : ", prj_data["Experiment.Accession"])
    #     print(pretty_print(rset))
    # if rstddevs2 and any(x is None for x in rstddevs2):
    #     print("RSD 1 : ", rstddevs2)
    #     print(pretty_print(rset))
    prj_data["Experiment.TotalRuns"] = len(raccs)
    prj_data["Experiment.TotalSpots"] = str(sum([int(x) for x in rspots if len(x) > 0]))
    prj_data["Experiment.TotalBases"] = str(sum([int(x) for x in rcounts if len(x) > 0]))
    prj_runs = []
    for zacc, zspot, zbase, zcount, zstdd, zchanged, zcount1, zstdd1, zcount2, zstdd2 in zip(raccs, rspots, rcounts, rlengths, rstddevs, rchanged, rlengths1, rstddevs1, rlengths2, rstddevs2):
        rzd = {}
        for key, val in prj_data.items():
            rzd[key] = val
        rzd["Run.Accession"] = zacc
        rzd["Run.NoSpots"] = zspot
        rzd["Run.NoBases"] = zbase
        rzd["Run.AvgReadLength"] = zcount
        rzd["Run.ReadLengthVariance"] = zstdd
        rzd["Run.Changed"] = zchanged
        rzd["Run.AvgReadLength1"] = zcount1
        rzd["Run.ReadLengthVariance1"] = zstdd1
        rzd["Run.AvgReadLength2"] = zcount2
        rzd["Run.ReadLengthVariance2"] = zstdd2
        prj_runs.append(rzd)
    return prj_runs


def xml_to_dfs(xmlfs):
    rtex = []
    print("Files : ", ",".join(xmlfs))
    for xfn in xmlfs:
        btree = CET.parse(xfn)
        xroot = btree.getroot()
        xpinfo = [{} for _ in xroot]
        for i, pelm in enumerate(xroot):
            try:
                xpinfo[i] = project_info(pelm)
            except AttributeError as ex:
                print(ex)
                print(pretty_print(pelm))
                xpinfo[i] = {}
        rtex += [xpx for xpx in xpinfo if len(xpx) > 0]
        print("Loaded File : ", xfn)
    return PD.DataFrame([item for sublist in rtex for item in sublist])

def load_aradf(json_file):
    aradf = PD.read_json(json_file)
    #print len(aradf)
    #print len(aradf.drop_duplicates())
    #
    study_url_pfx = "https://trace.ncbi.nlm.nih.gov/Traces/sra/?study="
    study_url = [study_url_pfx+x for x in aradf["Project.Accession"]]
    aradf.loc[:, "Project.URL"] = PD.Series(study_url).values
    expt_url_pfx = "https://www.ncbi.nlm.nih.gov/sra/"
    expt_url = [expt_url_pfx+x for x in aradf["Experiment.Accession"]]
    aradf.loc[:, "Experiment.URL"] = PD.Series(expt_url).values
    smp_url_pfx = "https://www.ncbi.nlm.nih.gov/biosample/"
    smp_url = [smp_url_pfx+x for x in aradf["Sample.Accession"]]
    aradf.loc[:, "Sample.URL"] = PD.Series(smp_url).values
    run_url_pfx = "https://trace.ncbi.nlm.nih.gov/Traces/sra/?run="
    run_url = [run_url_pfx+x for x in aradf["Run.Accession"]]
    aradf.loc[:, "Run.URL"] = PD.Series(run_url).values
    # aradf.iloc[0:2,][sel_cols]
    sel_cols = ['Project.Accession',
                'Project.Title',
                'Project.URL',
                'Experiment.Accession',
                'Experiment.Title',
                'Experiment.URL',
                'Experiment.TotalRuns',
                'Experiment.TotalSpots',
                'Experiment.TotalBases',
                'Run.Accession',
                'Run.NoSpots',
                'Run.NoBases',
                'Run.URL',
                'Run.AvgReadLength',
                'Run.ReadLengthVariance',
                'Run.Changed',
                'Run.AvgReadLength1',
                'Run.ReadLengthVariance1',
                'Run.AvgReadLength2',
                'Run.ReadLengthVariance2',
                'Experiment.Design',
                'Experiment.Instrument',
                'Experiment.Lib.Strategy',
                'Experiment.Lib.Source',
                'Experiment.Lib.Select',
                'Experiment.Lib.Layout',
                'Sample.Accession', 'Sample.Organism',
                'Sample.Title', 'Sample.Attributes',
                'Sample.Ecotype', 'Sample.Tissue', 'Sample.Stage',
                'Sample.Stress', 'Sample.Treatment',
                'Sample.URL'
               ]
    aradf2 = aradf.drop_duplicates()
    aradf3 = aradf2[sel_cols]
    return aradf3.sort_values(by=["Project.Accession", "Experiment.Accession",
                                  "Sample.Accession", "Run.Accession"])


def process_sra_meta(pdfn):
    aradf4 = load_aradf(pdfn)
    aradfp1 = aradf4.iloc[0:9002,] #.iloc[-1,]["Project.Accession"]
    aradfp2 = aradf4.iloc[9002:18003,] #.iloc[-1,]["Project.Accession"]
    aradfp3 = aradf4.iloc[18003:,] #.iloc[-1,]["Project.Accession"]
    aradfp1.to_csv("Arabidopsis_sra.P1.csv", encoding="utf-8")
    aradfp2.to_csv("Arabidopsis_sra.P2.csv", encoding="utf-8")
    aradfp3.to_csv("Arabidopsis_sra.P3.csv", encoding="utf-8")

def block_low(i, nproc, nelts):
    return (i*nelts)/nproc

def block_high(i, nproc, nelts):
    return (((i+1)*nelts)/nproc) - 1

def select_workflow_dsets(aradfin, rlerr=5):
    layouts = [u'SINGLE', u'PAIRED']
    platforms = [u'Illumina Genome Analyzer', u'Illumina Genome Analyzer IIx',
                 u'Illumina Genome Analyzer II', u'Illumina HiSeq 1000',
                 u'Illumina HiSeq 1500', u'Illumina HiSeq 2000',
                 u'Illumina HiSeq 2500', u'Illumina HiSeq 3000',
                 u'Illumina HiSeq 4000', u'Illumina MiSeq',
                 u'NextSeq 500', u'HiSeq X Ten']
    out_cols = [
        "Project.Accession", "Project.Title", "Project.URL",
        "Experiment.Accession", "Experiment.Title", "Experiment.URL",
        "Experiment.TotalRuns", "Experiment.TotalSpots", "Experiment.TotalBases",
        "Run.Accession", "Run.NoSpots", "Run.NoBases",
        "Run.AvgReadLength", "Run.ReadLengthVariance", "Changed",
        "Run.AvgReadLength1", "Run.ReadLengthVariance1", 
        "Run.AvgReadLength2", "Run.ReadLengthVariance2", "Run.URL",
        "Experiment.Design", "Experiment.Instrument", "Experiment.Lib.Strategy",
        "Experiment.Lib.Source", "Experiment.Lib.Select", "Experiment.Lib.Layout",
        "Sample.Accession", "Sample.Organism",
        "Sample.Title", "Sample.Attributes", 
        'Sample.Ecotype', 'Sample.Tissue', 'Sample.Stage',
        'Sample.Stress', 'Sample.Treatment',
        "Sample.URL",
        "Ecotype", "Mutant"
    ]
    rename_columns = {"Experiment.Lib.Layout" : "Layout",
                      "Experiment.Instrument" : "Platform",
                      "Project.Accession" : "Project",
                      "Experiment.Accession" : "Experiment",
                      "Sample.Accession" : "Sample",
                      "Run.Accession" : "Run",
                      "Run.NoSpots" : "NoSpots",
                      "Run.AvgReadLength" : "AvgReadLength",
                      "Run.ReadLengthVariance" : "ReadLengthVariance",
                      "Run.Changed" : "Changed",
                      "Run.AvgReadLength1" : "AvgReadLength1",
                      "Run.ReadLengthVariance1" : "ReadLengthVariance1",                      
                      "Run.AvgReadLength2" : "AvgReadLength2",
                      "Run.ReadLengthVariance2" : "ReadLengthVariance2"}
    final_order = ["Layout", "Platform", "Length", "NoDatasets",
                   "Project", "Experiment", "Sample",
                   "Run", "NoSpots",
                   "AvgReadLength", "ReadLengthVariance", "Changed",
                   "AvgReadLength1", "ReadLengthVariance1", 
                   "AvgReadLength2", "ReadLengthVariance2", "Run.URL"]
    arx2 = aradfin[(aradfin["Ecotype"].isin(['Col-0'])) &
                   (aradfin["Mutant"].isin(['WT']))]
    alldfs = []
    seldfs = []
    for ly in layouts:
        arxly = arx2[arx2["Experiment.Lib.Layout"] == ly]
        for px in platforms:
            for rl in [35.0, 50.0, 75.0, 100.0, 150.0, 200.0, 250.0, 300.0]:
                pxsel = arxly[(arxly['Experiment.Instrument'] == px) &
                              (arxly['Run.AvgReadLength'] > rl - rlerr + 1) &
                              (arxly['Run.AvgReadLength'] < rl + rlerr + 1)]
                if len(pxsel) == 0:
                    continue
                pxc = pxsel[out_cols].copy()
                #lrg = str(rl - rlerr).rjust(3, '0') + " - " + str(rl + rlerr).rjust(3, '0')
                lrg = '{:03} - {:03}'.format(int(rl-rlerr), int(rl+rlerr))
                #print lrg
                pxc['Length'] = PD.Series([lrg for _ in range(len(pxc))],
                                          index=pxc.index)
                if len(pxc) <= 10:
                    slc = pxc.copy()
                else:
                    pxc = pxc.sort_values(by=["Run.NoSpots"])
                    np = 5
                    ndf = len(pxc)
                    #print [(block_low(x,np,ndf), block_high(x,np,ndf)) for x in [0,1,2,3,4]]
                    slc = PD.concat([
                        pxc.iloc[block_low(0, np, ndf):block_high(0, np, ndf)+1].sample(2).copy(),
                        pxc.iloc[block_low(1, np, ndf):block_high(1, np, ndf)+1].sample(2).copy(),
                        pxc.iloc[block_low(2, np, ndf):block_high(2, np, ndf)+1].sample(2).copy(),
                        pxc.iloc[block_low(3, np, ndf):block_high(3, np, ndf)+1].sample(2).copy(),
                        pxc.iloc[block_low(4, np, ndf):block_high(4, np, ndf)+1].sample(2).copy()
                    ])
                pxc['NoDatasets'] = PD.Series([len(pxc) for _ in range(len(pxc))], index=pxc.index)
                pxc = pxc.rename(columns=rename_columns)
                pxc = pxc[final_order]
                alldfs.append(pxc)
                slc['NoDatasets'] = PD.Series([len(slc) for _ in range(len(slc))], index=slc.index)
                slc = slc.rename(columns=rename_columns)
                slc = slc[final_order]
                seldfs.append(slc)
                #print ly, px, rl, len(pxsel),
    return [PD.concat(alldfs), PD.concat(seldfs)]


def pandas_to_csv(json_files):
    pdfs = [load_aradf(jfx) for jfx in json_files]
    return PD.concat(pdfs)
