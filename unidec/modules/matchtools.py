"""Matching of peaks to candidate masses, modifications, and sequence pairs."""

import numpy as np
import pandas as pd
from unidec.modules.biopolymertools import calc_pep_mass
import time
import os
import math
import re


def nearestunsorted(array, target):
    """
    In an unsorted array, find the position of the element closest to the target.

    For a sorted array, the method nearest will be faster.
    :param array: Array
    :param target: Value
    :return: np.argmin(np.abs(array - target))
    """
    return np.argmin(np.abs(np.array(array) - target))


def lengths(array):
    top = []
    num = len(array)
    for i in range(0, num):
        start = int(array[i, 2])
        end = int(array[i, 3])
        top.append(end + 1 - start)
    return top


def combine(array2):
    lens = lengths(array2)
    tup = tuple(lens)
    startindex = array2[:, 2]
    startindex = startindex.astype(int)
    basemass = array2[:, 0]
    basemass = basemass.astype(float)
    omass = array2[:, 1]
    omass = omass.astype(float)
    finlist = []
    for index in np.ndindex(tup):
        total = np.sum((index + startindex) * omass + basemass)
        if total > 0:
            finlist.append(total)
    return finlist


def index_to_oname(index, startindex, names):
    # print(index, startindex, names)
    name = ""
    for i in range(0, len(index)):
        val = index[i] + startindex[i]
        if val > 0:
            if names[i] == "":
                name = name + str(val)
            else:
                name = name + str(val) + "[" + names[i] + "] "
    return name


def combine_all(array2):
    lens = lengths(array2)
    tup = tuple(lens)
    print("Starting combining all: ", np.prod(lens))
    startindex = array2[:, 2]
    startindex = startindex.astype(int)
    basemass = array2[:, 0]
    basemass = basemass.astype(float)
    omass = array2[:, 1]
    omass = omass.astype(float)
    # names = array2[:, 4]

    # namelist = np.array([index for index in np.ndindex(tup)])
    namelist = np.array(list(np.ndindex(tup)), dtype=np.dtype((int, len(lens))))
    # finlist = np.array([np.sum((index + startindex) * omass + basemass) for index in namelist])
    finlist = np.sum((namelist + startindex) * omass + basemass, axis=1)

    b1 = finlist != 0
    finlist = finlist[b1]
    namelist = namelist[b1]
    return finlist, namelist


def make_isolated_match(oligos):
    oligomasslist = []
    oligonames = []
    startindex = np.array([int(oligo[2]) for oligo in oligos], dtype=int)
    for i in range(0, len(oligos)):
        start = startindex[i]
        end = int(oligos[i][3])
        for j in range(start, end + 1, 1):
            newmass = float(oligos[i][0]) + j * float(oligos[i][1])
            if newmass > 0:
                oligomasslist.append(newmass)
                index = np.zeros(len(oligos)).astype(int)
                index[i] = j
                oligonames.append(index - startindex)

    oligomasslist = np.array(oligomasslist)
    return oligomasslist, oligonames


def make_all_matches(oligos):
    if len(oligos) > 1:
        oligos = np.array(oligos)
        oligomasslist, oligonames = combine_all(oligos)
        oligomasslist = np.array(oligomasslist)
    else:
        oligomasslist, oligonames = make_isolated_match(oligos)
    return oligomasslist, oligonames


def get_glyco_indexes(oligomerlist, printoutput=False):
    names = oligomerlist[:, 4]
    sname = ''
    hname = ''
    gname = ''
    fname = ''
    hindex = -1
    gindex = -1
    sindex = -1
    findex = -1
    for i, n in enumerate(names):
        if "SA" in n:
            sname = n
            sindex = i
        if "Hex" in n:
            hname = n
            hindex = i
        if "GlcNAc" in n:
            gname = n
            gindex = i
        if "Fuc" in n:
            fname = n
            findex = i
    if printoutput:
        print("Sialic Acid Name:", sname, sindex)
        print("Hexose Name:", hname, hindex)
        print("GlcNAc Name:", gname, gindex)
        print("Fucose Name:", fname, findex)
    return sindex, hindex, gindex, findex


def pair_glyco_matches(oligomasslist, oligonames, oligomerlist):
    oligomerlist = np.array(oligomerlist)
    startindex = oligomerlist[:, 2].astype(int)

    sindex, hindex, gindex, findex = get_glyco_indexes(oligomerlist)

    nmatches = len(oligonames)
    ns = np.zeros(nmatches)
    nh = np.zeros(nmatches)
    ng = np.zeros(nmatches)

    if sindex != -1:
        ns = oligonames[:, sindex] + startindex[sindex]

    if hindex != -1:
        nh = oligonames[:, hindex] + startindex[hindex]

    if gindex != -1:
        ng = oligonames[:, gindex] + startindex[gindex]
    # Number of Sialic Acid is less than or equal to number of hexoses
    b1 = ns <= nh
    # Number of Sialic Acids is also less than or equal to number of glcnacs
    b2 = ns <= ng
    b3 = np.logical_and(b1, b2)
    print(nmatches, len(oligomasslist[b3]))
    return oligomasslist[b3], oligonames[b3]


def match(pks, oligomasslist, oligonames, oligomerlist, tolerance=None, return_numbers=False):
    print("Starting Match")
    starttime = time.perf_counter()
    matches = []
    errors = []
    peaks = []
    names = []
    numbers = []

    oligomerlist = np.array(oligomerlist)
    startindex = oligomerlist[:, 2].astype(int)
    onames = oligomerlist[:, 4]

    for i in range(0, pks.plen):
        p = pks.peaks[i]
        target = p.mass
        nearpt = nearestunsorted(oligomasslist, target)
        match = oligomasslist[nearpt]
        error = target - match
        number = np.zeros(len(startindex))
        if tolerance is None or np.abs(error) < tolerance:
            name = index_to_oname(oligonames[nearpt], startindex, onames)
            if return_numbers:
                number = oligonames[nearpt] + startindex
        else:
            name = ""

        p.label = name
        p.match = match
        p.matcherror = error
        matches.append(match)
        errors.append(error)
        peaks.append(target)
        names.append(name)
        numbers.append(number)
    matchlist = [peaks, matches, errors, names]
    endtime = time.perf_counter()
    print("Matched in: ", endtime - starttime, "s")
    if return_numbers:
        return np.array(matchlist), np.array(numbers)
    else:
        return np.array(matchlist)


def file_to_df(path):
    extension = os.path.splitext(path)[1]
    if extension == ".csv":
        df = pd.read_csv(path)
    elif extension == ".xlsx" or extension == ".xls":
        df = pd.read_excel(path)
    else:
        print('Extension Not Recognized', extension)
        df = None
    return df


def sort_sitematches_by(indexes, masses, probs, type="mass"):
    """
    Simple function for sorting by either mass or probability
    :param indexes: The indexes array
    :param masses: The masses array
    :param probs: The probability array
    :param type: Either "mass" (default) or "prob" to sort by mass or probability respectively
    :return: indexes, masses, probabilities (all sorted)
    """
    # sort everything by either prob or mass
    if type == "prob":
        sortindex = np.argsort(probs)[::-1]  # Sort by decending probability
    else:
        sortindex = np.argsort(masses)
    smasses = masses[sortindex]
    sindex = indexes[sortindex]
    sprobs = probs[sortindex]
    return sindex, smasses, sprobs


# Function to generate the brute force lists needed for matching
def get_sitematch_list(gdf, sites=None, probs_cutoff=0,
                       masscolumn="Monoisotopic mass", namecolumn="Glycan", percent=True, sort="mass"):
    """
    Function to generate a list of potential mass matches from a DataFrame with different potential sites.
    The dataframe should include three+ columns. One column is the name of the species, specified by namecolumn.
    A second column with the mass of the species, specified by masscolumn.
    A third or more columns specifying the probabilities of finding a particular species at that site.
    The names of the columns specifying each site are specified by the sites parameter.
    :param gdf: A pandas DataFrame with the species as rows and the mass, name, and probabilities for each site as columns
    :param sites: A list of the column names for each of the sites.
        Probabilites are provided in each column for each species row at that site.
    :param probs_cutoff: Cutoff to remove probabilities below a certain value. Specified in percent.
    :param masscolumn: The name of the mass
    :param namecolumn: The name of the column in the DF specifying the species. Default is "Glycan".
    :param percent: True/False, specifies whether to assume probabilities are provided in percent and thus to divide by 100.
    :param sort: None to leave lists unsorted, "mass" to sort by mass, "prob" to sort by probabilities
    :return: indexes, masses, probs, names. Lists, all the same length. Each row a possible combination of site mods.
        Indexes is the index from the possible mods of each site for combination.
        Masses is the mass of that possible combination.
        Probs is the probability of that possible combination based on the product of each site.
        Names is the list of names in each site.
    """
    # Make data frames for each site with only the glycans with non-zero probability
    if sites is None:
        sites = ["S1", "S1", "S2", "S2", "S3", "S3"]
    dfs = [gdf[gdf[s] > probs_cutoff] for s in sites]
    lens = [len(df) for df in dfs]
    lsites = len(sites)
    # Extract the probs and masses to make it faster
    if percent:
        pvals = [dfs[i][s].to_numpy() / 100 for i, s in enumerate(sites)]
    else:
        pvals = [dfs[i][s].to_numpy() for i, s in enumerate(sites)]
    mvals = [dfs[i][masscolumn].to_numpy() for i, s in enumerate(sites)]
    names = [dfs[i][namecolumn].to_numpy() for i, s in enumerate(sites)]

    print("Starting to brute force combine...", lens)
    # Get all possible combinations of each
    combinations = list(np.ndindex(tuple(lens)))
    indexes = np.array(combinations, dtype=int).reshape(len(combinations), lsites)
    print("Total combinations: ", len(indexes))
    # Loop through the sites to calculate the probabilities and masses for all indexes
    probs = np.empty((lsites, len(indexes)))
    masses = np.empty((lsites, len(indexes)))
    for i, s in enumerate(sites):
        inds = indexes[:, i]
        probs[i] = pvals[i][inds]
        masses[i] = mvals[i][inds]
    probs = np.prod(probs, axis=0)
    masses = np.sum(masses, axis=0)

    if sort is not None:
        print("Sorting")
        indexes, masses, probs = sort_sitematches_by(indexes, masses, probs, type=sort)
    positive = probs > 0
    indexes, masses, probs = indexes[positive], masses[positive], probs[positive]
    print("Finished creating list. Starting to match.")
    return indexes, masses, probs, names


def sitematch_to_target(targetmass, indexes, masses, probs, tolerance=5):
    """
    Function to match a particular target mass to combinations provided
    :param targetmass: Mass to match to
    :param indexes: Indexes from get_sitematch_list
    :param masses: Masses from get_sitematch_list
    :param probs: Probabilities from get_sitematch_list
    :param tolerance: Tolerance (in mass units) of the match.
    :return: Selected indexes, masses, and probs arrays where all masses in the returned arrays are +/- tolerance away
        from the targetmass
    """
    b1 = np.abs(masses - targetmass) < tolerance
    return indexes[b1], masses[b1], probs[b1]


def index_to_sname(index, names, sitenames):
    print(index)
    fullname = ""
    for i in range(0, len(sitenames)):
        nindex = index[i]
        name = names[i][nindex]
        fullname += "[" + sitenames[i] + ":" + name + "]"
    return fullname


def site_match(pks, oligomasslist, oligoindexes, onames, sitenames, tolerance=None):
    """Annotate picked peaks with their nearest site-combination mass.

    Supply a nonempty mass vector and an index matrix with one row per
    candidate and one column per site. Its entries index the per-site
    option names in ``onames``. Observed and candidate masses and the
    tolerance must share units. A peak outside the strict tolerance still
    records the match mass and signed error, with an empty label.

    Returns
    -------
    numpy.ndarray
        Four rows containing observed masses, match masses, signed errors,
        and labels. Combining the rows can coerce the numbers to strings.
    """
    print("Starting Match")
    starttime = time.perf_counter()
    matches = []
    errors = []
    peaks = []
    names = []
    # print(len(oligomasslist), oligomasslist)
    # print(len(oligoindexes), oligoindexes)
    # print(onames)

    for i in range(0, pks.plen):
        p = pks.peaks[i]
        target = p.mass
        nearpt = nearestunsorted(oligomasslist, target)
        match = oligomasslist[nearpt]
        error = target - match

        if tolerance is None or np.abs(error) < tolerance:
            name = index_to_sname(oligoindexes[nearpt], onames, sitenames)
        else:
            name = ""

        p.label = name
        p.match = match
        p.matcherror = error
        matches.append(match)
        errors.append(error)
        peaks.append(target)
        names.append(name)

    matchlist = [peaks, matches, errors, names]
    endtime = time.perf_counter()
    print("Matched in: ", endtime - starttime, "s")
    return np.array(matchlist)


def sitematch_to_excel(indexes, masses, probs, names, peakmasses, protmass, sites, outfile):
    """
    Write out an Excel file with the potential matches for each peak
    :param indexes: Indexes list from get_sitematch_list
    :param masses: Masses list from get_sitematch_list
    :param probs: Probs list from get_sitematch_list
    :param names: Names list from get_sitematch_list
    :param peakmasses: List of peak masses to match against. Each will have its own sheet of potential masses in the excel file
    :param protmass: Mass of the constant protein to add to each possible mod to
    :param sites: List of site names to output. Doesn't need to match the get_sitematch_list above.
    :param outfile: Excel file path to write to.
    :return: None
    """
    with pd.ExcelWriter(outfile) as writer:
        # Loop through all peaks
        for mass in peakmasses:
            # Calculate the difference in mass between the measured peak and the protein mass
            peakdelta = mass - protmass
            # Match the glycan masses to the delta mass
            matchindexes, matchmasses, matchprobs = sitematch_to_target(peakdelta, indexes, masses, probs)

            # Create DataFrame and load with key data
            matchdf = pd.DataFrame()
            matchdf["Measured Delta Mass"] = np.zeros_like(matchmasses) + peakdelta
            matchdf["Match Mass"] = matchmasses
            matchdf["Error"] = matchmasses - peakdelta
            matchdf["Probability"] = matchprobs
            # Normalize the probabilities
            try:
                matchdf["Sum Norm Prob"] = matchprobs / np.sum(matchprobs)
                matchdf["Max Norm Prob"] = matchprobs / np.amax(matchprobs)
            except:
                matchdf["Sum Norm Prob"] = matchprobs * 0
                matchdf["Max Norm Prob"] = matchprobs * 0
            # Find the name of the glycan for each site from the index
            for i, s in enumerate(sites):
                inds = matchindexes[:, i].astype(int)
                if len(inds) > 0:
                    matchdf[s] = names[i][inds]
                else:
                    matchdf[s] = ""

            # print(matchdf)
            # Write to excel into a sheet with the peak mass as the name
            matchdf.to_excel(writer, sheet_name=str(mass))

'''
def calc_seqmasses(row):
    """
    Function to calculate a sequence mass from a row
    :param row: Row from a df with Sequence N as a column header for each sequence you want to calculate
    :return: Sequences, Masses, Labels
    """
    seqs = []
    masses = []
    labels = []
    for k in row.keys():
        if "Sequence" in k:
            seq = row[k]
            if type(seq) is str:
                seqs.append(seq)
                mass = calc_pep_mass(seq)
                masses.append(mass)
                labels.append(k)
            elif type(seq) is float or type(seq) is int:
                if math.isnan(seq):
                    seq = 0
                seqs.append("")
                masses.append(float(seq))
                labels.append(k)
    return np.array(seqs), np.array(masses), np.array(labels)'''


def parse_fmoddf(fmoddf):
    # print(fmoddf)
    total_mod_mass = 0
    total_mod_name = ""
    if fmoddf is not None:
        for i, row in fmoddf.iterrows():
            try:
                n = float(row["Number"])
                if math.isnan(n):
                    n = 1
            except:
                n = 1
            modmass = row["Mass"]
            modname = row["Name"]
            total_mod_mass += n * modmass
            total_mod_name += "+" + str(n) + "[" + modname + "]"
        print("Fixed Mods:", total_mod_mass, total_mod_name)
    return total_mod_mass, total_mod_name


def parse_vmoddf(vmoddf):
    # Set up the mod masses and labaels
    if vmoddf is not None:
        modmasses = vmoddf["Mass"].to_numpy()
        modlabels = vmoddf["Name"].to_numpy()
    else:
        modmasses = [0]
        modlabels = [""]

    # print("Variable Mods:", modmasses, modlabels)
    return modmasses, modlabels


def parse_global_fixed_mod(row):
    # Get the global fixed mod
    globalfixedmod = 0
    if "Global Fixed Mod" in row.keys():
        try:
            val = float(row["Global Fixed Mod"])
            if not math.isnan(val):
                globalfixedmod = val
                print("Global Fixed Mod:", globalfixedmod)
        except Exception:
            globalfixedmod = 0
    return globalfixedmod


def check_string_for_seq(redstring, pair):
    if redstring == "All":
        return True
    if redstring == "None":
        return False

    return re.search(rf"\bSeq{pair}\b", redstring) is not None


def calc_bispecific_correct(row, a_code="BsAb (Correct)", b_code="LC1 Mispair (Incorrect)",
                            c_code="LC2 Mispair (Incorrect)"):
    """
    Calculate the correct bispecific pairing from three columns of heights.
    Ref: https://pubmed.ncbi.nlm.nih.gov/27610742/
    :param row: df row with the three columns
    :param a_code: the code for the first column with the correct pairing
    :param b_code: the code for the second column with the incorrect pairing
    :param c_code: the code for the third column with the incorrect pairing
    :return: x, y, the fraction of the a peak that is correctly paired and light chain scrambled, respectively.
    """
    if a_code not in row.keys() or b_code not in row.keys() or c_code not in row.keys():
        return row
    # Get Heights
    a = row[a_code.lower() + " Height"]
    b = row[b_code.lower() + " Height"]
    c = row[c_code.lower() + " Height"]

    # Normalize
    s = np.sum([a, b, c])
    if s == 0:
        return row
    a /= s
    b /= s
    c /= s

    # Calculate
    d = (a / 2.) ** 2 - (b * c)
    if d > 0:
        x = (a / 2.) + np.sqrt(d)
    else:
        x = (a / 2.)
    y = a - x

    # Set
    row["BsAb Pairing Calculated (%)"] = x * 100
    row["Light Chain Scrambled (%)"] = y * 100

    return row


known_labels = ["Correct", "Incorrect", "Ignore"]


def calc_pairs(row, remove_zeros=True, fmoddf=None, keywords=None):
    """
    For use with UniDec Processing Pipeline
    Calculate the potential pairs from a row.
    :param row: Row from a df with Sequence N in the column heading designating the sequence. Seq N + Seq M will look for a pair.
    :param remove_zeros: Boolean to remove the pairs with masses of 0 from the output. Default is True.
    :param fmoddf: DataFrame of the Fixed Modifications to use for the sequences. If None, will not use any.
    :param keywords: Column labels to look for in the row. Default is None, which uses known_labels.
    :return: Masses of pairs, labels of potential pairs
    """
    labels = []
    pairs = []
    pyroglu = False

    # If keywords is None, use the known labels
    if keywords is None:
        keywords = known_labels

    redstring = ""
    # Try to get reduced things
    if "Disulfides Oxidized" in row.keys():
        redstring = str(row["Disulfides Oxidized"])
        # print(redstring)

    modstring = ""
    # Try to get reduced things
    if "Apply Fixed Mods" in row.keys():
        modstring = str(row["Apply Fixed Mods"])
        # print(modstring)

    # Check if PyroGlu keyword is in the row
    if "PyroGlu" in row.keys():
        pyroglu = row["PyroGlu"]
        # check if it is a boolean
        if type(pyroglu) is bool:
            pass
        elif type(pyroglu) is str:
            pyroglu = pyroglu.lower() == "true"
        elif pyroglu is None:
            pyroglu = False
        else:
            print("Error parsing PyroGlu:", pyroglu)
            pyroglu = False

    total_mod_mass, total_mod_name = parse_fmoddf(fmoddf)

    # Loop through the rows and look for a known_label in the key
    for k in row.keys():
        for label in keywords:
            if label in k:
                pairing = row[k]
                # If it has a sequence, calculate parse the sequence name into an array
                if type(pairing) is str and "Seq" in pairing:
                    pairing = pairing.replace("Seq", "")
                    pairing = np.array([p.strip() for p in pairing.split("+")])
                    # If any have * in them, assume that's multiplication
                    if any("*" in p for p in pairing):
                        print("Parsing Multiplication in Pairing:", pairing)
                        newpairing = []
                        for p in pairing:
                            if "*" in p:
                                mult = p.split("*")
                                try:
                                    n = int(mult[0])
                                except:
                                    n = 1
                                for i in range(n):
                                    newpairing.append(mult[1].strip())
                            else:
                                newpairing.append(p)
                        pairing = np.array(newpairing)
                        print("New Pairing:", pairing)
                    print(pairing)
                    # pairing = pairing.astype(int)
                    pairs.append(pairing)
                    labels.append(k)
                # If it is a float or int, add it to the array
                elif type(pairing) is float or type(pairing) is int:
                    if math.isnan(pairing):
                        pairing = 0
                    pairs.append([pairing])
                    labels.append(k)
                else:
                    # If it's a string without Seq or something else, try to make it a float
                    try:
                        p = float(pairing)
                        pairs.append([p])
                        labels.append(k)
                    except:
                        print("Error parsing pairing:", pairing, label)

    # Loop through the pairs and calculate their masses
    pmasses = []
    for i, pair in enumerate(pairs):
        masses = []
        missing = []
        for j, p in enumerate(pair):
            mass = 0
            found = True
            # If it is a number, just use it
            if type(p) is float or type(p) is int:
                if math.isnan(p):
                    p = 0
                mass = float(p)
            # If it is a string, parse it
            else:
                # Find the sequence
                seqname = "Sequence " + str(p)
                # Check if it should be reduced
                reduced = check_string_for_seq(redstring, p)
                found = False

                for k in row.keys():
                    if k == seqname:
                        seq = row[k]
                        # An empty cell is a missing sequence, not a mass of zero
                        found = not (pd.isna(seq) or (type(seq) is str and not seq.strip()))
                        if not found:
                            break
                        # Calculate mass of the sequence
                        if type(seq) is str:
                            mass = calc_pep_mass(seq, all_cyst_ox=reduced, pyroglu=pyroglu)
                        elif type(seq) is float or type(seq) is int:
                            # If it's already a number, just use it
                            mass = float(seq)
                        else:
                            # Something is wrong
                            print("Likely error in mass value: ", seq)
                            mass = 0

            applyfixedmod = check_string_for_seq(modstring, p)
            # Add the fixed mods
            if mass != 0 and (modstring == "" or applyfixedmod):
                mass += total_mod_mass

            # Add the mass to the list
            masses.append(mass)
            if not found:
                missing.append(seqname)

        if missing:
            # A partial mass could match the wrong peak
            print("Skipping", labels[i], "because of missing", ", ".join(missing))
            masses = []

        pmass = np.sum(masses)
        pmasses.append(pmass)
    '''
    # Add the individual sequences if desired
    if include_seqs:
        for k in row.keys():
            if "Sequence" in k:
                seq = row[k]
                if type(seq) is str:
                    mass = calc_pep_mass(seq, pyroglu=pyroglu)
                elif type(seq) is float or type(seq) is int:
                    if math.isnan(seq):
                        seq = 0
                    mass = float(seq)
                else:
                    print("Likely error in mass value: ", seq)
                    mass = 0

                # Add the fixed mods
                if mass != 0:
                    mass += total_mod_mass
                pmasses.append(mass)
                labels.append(k)'''

    # Convert to numpy arrays
    pmasses = np.array(pmasses)
    labels = np.array(labels)

    # Remove zeros if desired
    if remove_zeros:
        b1 = pmasses > 0
        pmasses, labels = pmasses[b1], labels[b1]
    return pmasses, labels


def UPP_check_peaks(row, pks, tol, vmoddf=None, fmoddf=None, favor="Closest", integrate=False):
    # Get Peak Masses and Heights
    peakmasses = pks.masses
    if integrate:
        peakheights = [p.integral for p in pks.peaks]
    else:
        peakheights = [p.height for p in pks.peaks]


    # Get the favored match
    if "Favored Match" in row.keys():
        favor = row["Favored Match"]
        print("Favoring:", favor)

    # Get the global fixed mod
    globalfixedmod = parse_global_fixed_mod(row)

    # Calculate the potential pairs
    pmasses, plabels = calc_pairs(row, fmoddf=fmoddf)
    # Add the global fixed mod
    pmasses += globalfixedmod
    # print(peakmasses)
    print(np.transpose([pmasses, plabels]))
    if len(pmasses) == 0:
        print("No masses found. Exiting Pair Mode.")
        return row
    plabelints = np.zeros(len(plabels))

    # Get Variable Mods
    modmasses, modlabels = parse_vmoddf(vmoddf)

    # Create a grid of all possible combinations of peak masses and mod masses
    pmassgrid = np.array([modmasses + p for p in pmasses])
    # TODO: Allow a flag to turn off mods to ignore.

    # Set up the arrays to store the results
    correctint = 0
    incorrectint = 0
    unmatchedint = 0
    ignoreheight = 0
    ncorr = 0
    nincorr = 0
    nunmatched = 0
    nignore = 0
    totalint = np.sum(peakheights)
    matches = []
    matchstring = ""
    # Loop through the peaks and find the closest match
    for i, p in enumerate(pks.peaks):
        # Find the minimum error
        peakmass = p.mass
        errors = peakmass - pmassgrid
        abserr = np.abs(errors)
        minerror = np.amin(abserr)

        # Get the number of matches
        b1 = abserr < tol
        # Set some values on peak object
        p.numberalts = np.sum(b1)

        # If there are more than one matches, find all possible matches within the tolerance
        true_indexes = np.argwhere(b1)
        true_errors = abserr[b1]
        labels = plabels[true_indexes[:, 0]]

        p.altmatches = np.array([plabels[x[0]] + "+" + modlabels[x[1]] for x in true_indexes])
        p.altmatcherrors = errors[b1]

        # If something is within the tolerance, add it to the list
        if minerror < tol:
            # If the goal is to favor the closest, find the closest match and use that
            if favor == "Closest":
                closeindex2D = np.unravel_index(np.argmin(np.abs(pmassgrid - peakmass)), pmassgrid.shape)
            else:
                # Otherwise, if there is a single match, use that
                if p.numberalts == 1:
                    closeindex2D = np.unravel_index(np.argmin(np.abs(pmassgrid - peakmass)), pmassgrid.shape)
                else:
                    # If there are any matches with labels that match the favored, use those
                    if favor == "Incorrect":
                        favored_indexes = np.array(
                            ["Correct" not in label and "Ignore" not in label for label in labels])
                    else:
                        favored_indexes = np.array([favor in label for label in labels])

                    if np.sum(favored_indexes) > 0:
                        # Select the closet match from the favored matches
                        true_indexes = true_indexes[favored_indexes]
                        true_errors = true_errors[favored_indexes]
                        closeindex2D = true_indexes[np.argmin(true_errors)]
                    else:
                        # Otherwise, default back to the closest match
                        closeindex2D = np.unravel_index(np.argmin(np.abs(pmassgrid - peakmass)), pmassgrid.shape)

            closeindex = closeindex2D[0]
            # print(pmassgrid.shape, closeindex2D)
            p.match = pmassgrid[tuple(closeindex2D)]
            p.matcherror = peakmass - p.match

            label = plabels[closeindex] + "+" + modlabels[closeindex2D[1]]

            # Exclude the chosen label from both alternative arrays.
            alternatives = p.altmatches != label
            p.altmatches = p.altmatches[alternatives]
            p.altmatcherrors = p.altmatcherrors[alternatives]

            # Remove the terminal + if it exists
            if label[-1] == "+":
                label = label[:-1]
            if label[-2:] == "+ ":
                label = label[:-2]

            matches.append(label)
            matchstring += " " + label

            rowkey = plabels[closeindex]

            if "Correct" in rowkey:
                # print("Correct", peakmass, label)
                correctint += peakheights[i]
                p.color = [0, 1, 0]  # Green
                ncorr += 1

            elif "Ignore" in rowkey:
                # print("Ignore", peakmass, label)
                p.color = [0, 0, 1]  # Blue
                totalint -= peakheights[i]  # Remove this from the total intensity]
                ignoreheight += peakheights[i]
                nignore += 1

            else:  # calc_pairs only returns Correct, Ignore, and Incorrect labels.
                incorrectint += peakheights[i]
                p.color = [1, 0, 0]  # Red
                nincorr += 1

            plabelints[closeindex] += peakheights[i]

        else:
            label = "Unknown"
            matches.append("")
            # print("Unmatched", peakmass)
            unmatchedint += peakheights[i]
            p.color = [1, 1, 0]  # Yellow
            p.match = 0
            p.matcherror = 0
            nunmatched += 1
        p.label = label

    for i, label in enumerate(plabels):
        newrowkey = label.lower() + " Height"
        row[newrowkey] = plabelints[i]

        newrowkey2 = label.lower() + " %"
        if totalint != 0:
            value = plabelints[i] / totalint * 100
        else:
            value = 0
        row[newrowkey2] = value
        # print(row[newrowkey2], newrowkey2)

    row["Total Height"] = totalint
    row["Total correct Height"] = correctint
    row["Total incorrect Height"] = incorrectint
    row["Total unmatched Height"] = unmatchedint
    row["Total ignored Height"] = ignoreheight

    # Calculate the percentages
    if totalint != 0:
        percents = np.array([correctint, incorrectint, unmatchedint]) / totalint * 100
    else:
        percents = np.array([0.0, 0.0, 0.0])
    # print(percents)
    if correctint + incorrectint > 0:
        percents2 = np.array([correctint, incorrectint]) / (correctint + incorrectint) * 100
    else:
        percents2 = np.array([0, 0])
    # print(percents2)

    row["correct %"] = percents[0]
    row["incorrect %"] = percents[1]
    row["unmatched %"] = percents[2]
    row["correct % Matched Only"] = percents2[0]
    row["incorrect % Matched Only"] = percents2[1]
    row["Matches"] = matchstring

    row = calc_bispecific_correct(row)

    row["NumCorr"] = ncorr
    row["NumIncorr"] = nincorr
    row["NumUnmatched"] = nunmatched
    row["NumIgnored"] = nignore

    return row


def dar_calc(pks, protein_mass, drug_mass, min_drugs, max_drugs, tolerance, integrate=False):
    """
    Calculate the DAR for a given ADC. This is the weighted average of the number of drugs conjugated to the antibody.
    Matched peaks are labeled and colored green. All other peaks are colored yellow.

    :param pks: The peaklist object
    :param protein_mass: The mass of the protein
    :param drug_mass: The mass of the drug
    :param min_drugs: The minimum number of drugs conjugated
    :param max_drugs: The maximum number of drugs conjugated, inclusive
    :param tolerance: The tolerance for matching the ADC mass to a peak
    :param integrate: Whether to weight by the peak integrals instead of the heights
    :return: The DAR, or -1 if there are no peaks or no matches
    """
    # Get the peaks
    peak_masses = np.array([p.mass for p in pks.peaks])
    if len(peak_masses) == 0:
        print("Error in DAR calculation, no peaks available")
        return -1
    if integrate:
        peak_heights = np.array([p.integral for p in pks.peaks])
    else:
        peak_heights = np.array([p.height for p in pks.peaks])
    # Set all peaks to yellow
    for p in pks.peaks:
        p.color = [1, 1, 0]
        p.label = ""

    # Loop over all the possible numbers of drugs conjugated
    adc_heights = []
    adc_nums = []
    for i in range(min_drugs, max_drugs + 1):
        # Calc the mass of the protein + drug
        adc_mass = protein_mass + drug_mass * i
        # Find the closest peak to the mass
        cindex = np.argmin(np.abs(peak_masses - adc_mass))
        closest_peak = peak_masses[cindex]
        # If the closest peak is within the tolerance, use it
        if np.abs(closest_peak - adc_mass) < tolerance:
            # Get the peak height
            peak_height = peak_heights[cindex]
            # Add the peak height to the list
            adc_heights.append(peak_height)
            adc_nums.append(i)

            # Format peak
            pks.peaks[cindex].color = [0, 1, 0]
            pks.peaks[cindex].label = "ADC+" + str(i) + " Drugs"
        else:
            # Otherwise, add a zero
            adc_heights.append(0)
            adc_nums.append(i)

    # Make a numpy array of the heights and nums
    adc_heights = np.array(adc_heights)
    adc_nums = np.array(adc_nums)
    # Get the total ADC intensity
    total_adc = np.sum(adc_heights)
    if total_adc == 0:
        print("Error in DAR calculation, no intensity matched to ADC")
        return -1
    else:
        # Get the weighted average number of drugs conjugated
        dar_val = np.sum(adc_nums * adc_heights) / total_adc
        # Get the standard deviation of the number of drugs conjugated

        print("DAR:", dar_val)
        return dar_val
