# DOCGROUP: Autophase pinch

def autops(data, fn, p0=0.0, p1=0.0):
    """
    Automated phase correction from NMRglue by https://github.com/jjhelmus

    support for automatic phasing of NMR data, linear phase correction
    
    Parameters::

        data        ndarray, array of NMR data.
        fn          str or function, algorithm to use for phase scoring. 
                    Built in functions can be specified by one of the following strings: 
                        "acme", "peak_minima"
        p0          float, initial zero order phase in degrees.
        p1          float, initial first order phase in degrees.

    output::

        ndata       ndarray, phased NMR data.
    """

    import numpy as np
    import scipy.optimize
    from io import StringIO # Python3 use: from io import StringIO
    from contextlib import redirect_stdout

    
    if not callable(fn):
        fn = {
            'peak_minima': _ps_peak_minima_score,
            'acme': _ps_acme_score,
        }[fn]
    
    opt = [p0, p1]
    with StringIO() as buf, redirect_stdout(buf):   
        opt = scipy.optimize.fmin(fn, x0=opt, args=(data, ))
        mystdout = buf.getvalue()
    return ps(data, p0=opt[0], p1=opt[1]), opt[0], opt[1], mystdout


def _ps_acme_score(ph, data):
    """
    Phase correction using ACME algorithm by Chen Li et al.

    Journal of Magnetic Resonance 158 (2002) 164-168
    
    Parameters::

        pd      tuple, current p0 and p1 values
        data    ndarray, array of NMR data.
    
    Returns::

        score : float, value of the objective function (phase score)
    """

    import numpy as np

    stepsize = 1

    phc0, phc1 = ph

    s0 = ps(data, p0=phc0, p1=phc1)
    data = np.real(s0)

    # Calculation of first derivatives
    ds1 = np.abs((data[1:]-data[:-1]) / (stepsize*2))
    p1 = ds1 / np.sum(ds1)

    # Calculation of entropy
    p1[p1 == 0] = 1

    h1 = -p1 * np.log(p1)
    h1s = np.sum(h1)

    # Calculation of penalty
    pfun = 0.0
    as_ = data - np.abs(data)
    sumas = np.sum(as_)

    if sumas < 0:
        pfun = pfun + np.sum((as_/2) ** 2)

    p = 1000 * pfun

    return h1s + p


def _ps_peak_minima_score(ph, data):
    """
    Phase correction using simple minima-minimisation around highest peak

    This is a naive approach but is quick and often achieves reasonable
    results.  The optimisation is performed by finding the highest peak in the
    spectra (e.g. TMSP) and then attempting to reduce minima surrounding it.
    
    Parameters::
    
        pd : tuple, current p0 and p1 values
        data : ndarray, array of NMR data.

    Returns::

        score : float, value of the objective function (phase score)
    """

    phc0, phc1 = ph

    s0 = ps(data, p0=phc0, p1=phc1)
    data = np.real(s0)

    i = np.argmax(data)
    mina = np.min(data[i-100:i])
    minb = np.min(data[i:i+100])

    return np.abs(mina - minb)

def ps(data, p0=0.0, p1=0.0, inv=False):
    """
    Linear phase correction

    Parameters::

        data : ndarray
            Array of NMR data.
        p0 : float
            Zero order phase in degrees.
        p1 : float
            First order phase in degrees.
        inv : bool, optional
            True for inverse phase correction

    Returns::

        ndata : ndarray
            Phased NMR data.
    """

    import numpy as np

    p0 = p0 * np.pi / 180.  # convert to radians
    p1 = p1 * np.pi / 180.
    size = data.shape[-1]
    apod = np.exp(1.0j * (p0 + (p1 * np.arange(size) / size))).astype(data.dtype)
    if inv:
        apod = 1 / apod
    return apod * data

# DOCGROUP: musuite tools

from musr2py import MuSR_td_PSI_bin as psiload
class Psiload(psiload):
    """ add get_facility() method"""

    def get_facility(self):
        """PSI"""

        return "PSI" 

def derange(string,vmax,pack=1):
    """
    reads plot, fit, fft ranges string of ``*varargs``

    assumes it contains 2, 3, 4 or 5 csv or space separated values

    input::

        string,     ranges
        vmax,       max stop, for default output
                    note: for bins max stop is histoLength-1 

    ``**kwarg`` = default::

        pack = 1    for default output

    output::

        x_range,    tuple of integers or floats
                        depending on ``*varargs`` number 
            5:          start, stop, packe, last, packl  # for plot
                        last > vmax or stop >= last raise ValueError,
            4:          not valid, often a mistake 
            3:          start, stop, pack
                        last > vmax raise ValueError 
            2:          start, stop (pack is added)
                    default 0,vmax,pack, if checks fail
        errmsg,     string, '' if ok
                    checks (stop>start, bin <stop-start, last < vmax) 

    User isinstance(vmax,float) to distinguish floats (fft) from integers (fit and plot) 

    Used in musuite (mufit and mufitplot)
    """

    from re import split as splt
    from numpy import integer
    errmsg = False
    x_range = splt("[\\s,]+",string) # assume ',' or ' ' is the separator
    if len(x_range)==1: # wrong syntax
        errmsg = f'{string} is not a bin range (lacks separators)'
    if not errmsg:
        try: # three items are they integers floats or misprints?
            if isinstance(vmax,(int,integer)): # should be three integers
                x_range = [int(chan) for chan in x_range] # breaks if non digits in x_range 
            else:  # should be three floats
                x_range = [float(chan) for chan in x_range] # breaks if non digits in x_range 
            if len(x_range)==2:
                x_range.append(pack) # guarantees three items
            elif len(x_range)==4: raise ValueError(f'{string}: 4 items, a typo?')
            elif len(x_range)>5: raise ValueError(f'{string}: too many items, a typo?')
            if x_range[0]<0: raise ValueError(f'{string}: start < 0')
            if x_range[1]<x_range[0]: raise ValueError(f'{string}: start > stop')
            if x_range[2]>(x_range[1]-x_range[0])//2: raise ValueError(f'{string}: pack too large')
            if x_range[1]>vmax: raise ValueError(f'{string}: maximum {vmax} exceeded')
            if len(x_range)==5:
                if x_range[4]>(x_range[3]-x_range[1])//2: raise (f'{string}: late pack too large')
                if x_range[1]>=x_range[3]: raise (f'{string} not a double range')
                if x_range[3]>vmax: raise ValueError(f'{string} maximum {vmax} exceeded') 
        except ValueError as e:
            errmsg = str(e)
    return x_range, errmsg # a list of values (int or float as appropriate)
    
def derun(string):
    """
    parses runlist string, according to shorthand

    output::
        
        list of runs,   a list of lists of integer
        errmsg,         None is OK

    shorthand::
        
        expects comma separated items
        looks for 'l','l:m','l+n+m','l:m:-1','l:+m',ìl+:m'
            where l, m, n are integers
            l+:m or m:+n mean that l:m are added 
            l:m:-1 means reverse order, from m to l in increments of -1
            also more than one, comma separated 

        rejects all other characters

    Used in musuite and mudashed
    """

    import re
    from copy import deepcopy as cp
    s = []
    try:
    # substitute ',' followed by spaces by plain ','
        string_in = cp(string)
        string = re.sub(r",\s+", ",", string.strip())
    # substitute multiple consecutive spaces with ',' in strings separated by spaces only
        string = re.sub(r"\s+", ",", string) #
    # systematic str(int(b[])) to check that b[] ARE integers
        for b in string.split(','): # csv
            kminus = b.find(':-1') # '-1' means reverse order
            kcolon = b.find(':') # ':' and '+' are mutually exclusive
            kplus = b.find('+')
            kpluspan, plus = b.find('+:'), '+:'
            if kpluspan<0: kpluspan, plus = b.find(':+'), ':+'
            #print(kminus,kcolon,kplus)

            if kpluspan>0: # add run span
                start = int(b.split(plus)[0])
                stop = int(b.split(plus)[1])
                if stop < start: raise ValueError(f'{b}: {start} > {stop}')
                s.append([str(r) for r in range(start,stop+1)])
            elif kminus<0 and kcolon<0 and kplus<0: # single run, no run addition
                int(b) # produces an Error if b is not an integer
                s.append([b]) # append single run string   
            else:
                if kminus>0 and kminus == kcolon:
                    return [], 'l:-1 is illegal'
                elif kplus>0:
                    # add files, append a list or run strings
                    ss = []
                    k0 = 0
                    while kplus>0: # str(int(b[]))
                        ss.append(int(b[k0:kplus])) 
                        k0 = kplus+1
                        kplus = b.find('+',k0)
                    ss.append(int(b[k0:]))
                    s.append([str(q) for q in ss])
                else:
                    # either kminus=-1 (just a range) or  kcolon<kminus, (range in reverse order)
                    # in both cases:
                    if kminus<0:
                        #print(int(b[:kcolon]),int(b[kcolon+1:]))
                        if int(b[:kcolon])>int(b[kcolon+1:]):
                            return [], 'l:m must have l<m'
                        for j in range(int(b[:kcolon]),int(b[kcolon+1:])+1):
                            s.append([str(j)]) # append single run strings
                    else:
                        ss = [] 
                        # # :-1 reverse order
                        if int(b[:kcolon])>int(b[kcolon+1:kminus]):
                            return ss, 'l:m:-1 must have l<m'
                        for j in range(int(b[:kcolon]),int(b[kcolon+1:kminus])+1):
                            ss.append([str(j)]) # append single run strings
                        ss = ss[::-1]
                        for sss in ss:
                            s.append(sss)
        return s, None
    except:
        return [], 'not a valid string: {}'.format(string_in)

def findall(p, s):
    """
    provides an iterator for all positions of pattern p in string s.
    
    test as::

        for i in findall('x','xaxxa, che xifo!'):
            print(i) 

    Used in translate, other tools (see also re.findall)
    """

    i = s.find(p)
    while i != -1:
        yield i
        i = s.find(p, i+1)
   
def get_datafilename(datafile,run):
    """
    creates a datafilename from a template and a run number (str)

    input::
    
        datafile,   name for run template, 
                        e.g. '/fullpath/deltat_gps_tdc_0935.bin'
        run,        string of run digits, e.g. '1001'
    
    output::
    
        new_string, '/fullpath/deltat_gps_tdc_1001.bin'
    
    Works also for ISIS, makes muzeropad deprecated.
    Used in musuite
    """
    
    import re
    datafile_suffix = datafile[-5:].split('.')[1]
    dot = '.'
    dot_suffix = dot+datafile_suffix
    datafile_nosuffix = datafile.split(dot_suffix)[0]
    # print(datafile_nosuffix)    
    # assuming that the datafile_nosuffix is path+datafile_header+run_number e.g. path+'deltat_tdc_gps_3245'
    # or path+'MUSR00102546.nxs', oldrun = '102546' datafileprefix = path+'MUSR00' 
    # should be ok to assume that run does not go before run 546 ...
    padded = re.match('.*?([0-9]+)$', datafile_nosuffix).group(1) # run string of digits, including padding zeros
    oldrun = str(int(padded)) # strip padding zeros
    datafileprefix = datafile[:datafile.find(oldrun)] # prefix up to original zero padding
    if not run:
        return "" # a try
    if len(run)-len(oldrun)>0:
        datafilename = datafileprefix[:len(oldrun)-len(run)]+run+dot_suffix
    elif len(run)-len(oldrun)==-1:
        datafilename = datafileprefix+'0'+run+dot_suffix
    elif len(run)-len(oldrun)==-2:
        datafilename = datafileprefix+'00'+run+dot_suffix
    elif len(run)-len(oldrun)==-3:
        datafilename = datafileprefix+'000'+run+dot_suffix
    else:
        datafilename = datafileprefix+run+dot_suffix
    # print('datafilename in tools: {}'.format(datafilename))
    return datafilename

def get_grouping(groupcsv):
    """
    translates single group shorthand into grouping np.array

    input::

        groupcsv,   shorthand csv string, 
                        e.g. '1:3,5' or '1,3,5' etc.
                            self.suite.group[k]["forward"] 
                            or ["backward"]
    
    output::

        grouping,   np.array of int indices, 0 based
                    errmsg, str if wrong syntax
    
    Used in musuite
    """
    import numpy as np

    # two shorthands: either a list, comma separated, such as 1,3,5,6 
    # or a pair of integers, separated by a colon, such as 1:3 = 1,2,3 
    # only one column is allowed, but 1, 3, 5 , 7:9 = 1, 3, 5, 7, 8, 9 
    # or 1:3,5,7 = 1,2,3,5,7  are also valid
    # no more complex nesting (3:5,5,8:10 is not allowed)
    #       get the shorthand from the gui Text 
    #groupcsv = groupcsv.replace('.',',') # can only be a mistake: '.' means ','
    try:
        if groupcsv.find(':')==-1: # no colon, it's a pure csv
            grouping = np.array([int(ss) for ss in groupcsv.split(',')]) # read it
        else:  # colon found                 
            if groupcsv.find(',')==-1: # (no commas, only colon, must be n:m)
                nm = [int(w) for w in groupcsv.split(':')] # read n m
                grouping = np.array(list(range(nm[0],nm[1]+1))) # single counters
            else: # general case, mixed csv and colon
                p = groupcsv.split(':') # '1,2,3,4,6' '7,10,12,14' '16,20,23'
                ncolon = len(p)-1 
                grouping = np.array([])
                for k in range(ncolon):
                    q = p[k].split(',') # ['1' '2' '3' '4' '6']
                    if k>0:
                        last = int(q[0])
                        grouping = np.concatenate((grouping,np.array(list(range(first,last+1)))))
                        first = int(q[-1])
                        grouping = np.concatenate((grouping,np.array(list(int(w) for w in q[1:-1]))))
                    elif k==0:
                        first = int(q[-1])
                        grouping = np.concatenate((grouping,np.array(list(int(w) for w in q[:-1]))))
                q = p[-1].split(',') # '22','25'
                last = int(q[0])
                grouping = np.concatenate((grouping,np.array(list(range(first,last+1)))))
                grouping = np.concatenate((grouping,np.array(list(int(w) for w in q[1:])))).astype(int)

        grouping -=1 # this is counter index, remove 1 for python 0-based indexing 
    except Exception as e:
        grouping = str(e) # np.array([-1]) # error flag
        
    return grouping

def short_path(path,startup_path):
    '''
    try to shorten path keeping main log info

    input:: 
    
        path, full
        startup_path, root of mujpy 

    output::

        removes common path, relative path
    
    used in musuite.py mufit.py 
    '''

    from pathlib import Path
    home = Path.home().as_posix()
    path = path[2:] if path[0:2]=='..' else path
    if path == startup_path:
        return './'
    else:
        # print('tools short_path path {}\n startup_path {}'.format(path,startup_path))
        index = next((i for i, (char1, char2) in enumerate(zip(path, startup_path)) if char1 != char2), None)

        index = len(startup_path) if index == None else index
        k = index -1 if path[index-1] == '/' else index
        # print('index {}, k {}'.format(index,k))
        short_path = '~/'+path[index:] if path[0:k] == home else '.'+path[k:]
        return short_path

def get_title(run,notemp=False,nofield=False):
    """
    returns standard title

    input::
        
        run,    run instance (musr2py, muroot2py, muisis2py)

    ``**kwargs`` = default::

        notemp = False 
        nofield = False

    Used in tools mufit musuite mudashed
    """
    title = [(run.get_sample()).rstrip()]
    title.append((run.get_orient()).rstrip())  
    if not notemp:
        tstr = run.get_temp()
        try:
            temp = float(tstr[:tstr.index('K')])
        except:
            temp = float(tstr)
        title.append('{:.1f}K'.format(temp))
    if not nofield:
        field = run.get_field()
        try:
            title.append('{:.0f}mT'.format(float(field[:field.index('G')])/10))
        except:
            title.append('{:.0f}mT'.format(float(field)/10))
    return ' '.join(title)    
    
def get_run_title(the_suite):
    """
    run + title for log purposes

    input::

        the_suite,      a suite instance, loaded

    output::

        list of run and title strings
            one per group and per runin the run 
                replicates run number + title

    Used only in mufitplot (fit and fft)  
    """
    from mujpy.tools.tools import get_title
    run_title = []
    for run in the_suite._the_runs_:
        for kgroup in range(len(the_suite.grouping)):
                run_title.append(str(run[0].get_runNumber_int())+'-'+get_title(run[0]))
    return run_title
    
def step(x,a,n,dn,b):
    """
    step function from norm.cdf
    
    Used in musuite.promptfit
    """

    from scipy.stats import norm
    # error function as step function for t=0 in HIFI
    return a+b*norm.cdf(x,n,dn)

def scan_hifi_t0_step(y,n):
    """
    produces guess for hifi t=0 bin, to be fed to a step fit function
    
    input::
        
        y,  detector counts
        n,  range for running averages

    output::

        istop,      guess for t=0 
                        detected as an upstep in counts
                        from unning averages over n bins
                    -1 non detected upstep

    used by musuite.promptfit 
    """
    # check running average of (n bins,n skips,n bins) 
    # with two means m1,m2 and two variances s21,s22, against step pattern
    # compares m2-m1 with sqrt(s21+s22)
    from numpy import sqrt
    istart = []
    istop = []
    for k in range(y.shape[0]-n):
        m1,m2 = y[k:k+n].sum()/n, y[k+2*n:k+3*n].sum()/n
        s = sqrt(((y[k:k+n]-m1)**2).sum()/(n-1)+ ((y[k+2*n:k+3*n]-m2)**2).sum()/(n-1))
        if m2-m1>s:
            if not istart:
                istart = k+n
            elif not istop:
                istop = k+n
            elif istop == k+n-1:
                istop = k+n
        if istop and istart:
            if istop-istart == n:
                return istop
    return -1

# DOCGROUP: mufit-plot tools

def TauMu_mus():
    """
    muon mean lifetime in microsecond

    from Particle Data Group 2022,
    Review of Particle Physics (PDF). Chinese Physics C. 40 (10) p.714,
    http://bib-pubdb1.desy.de/record/311549/files/cpc_40_10_100001.pdf 
    """

    return 2.196981 # error 0.000002
    
def _errors_(component):
    """
    suggested steps for each mumodel component parameter

    inputs:: 

        mucomponent name, as in _available_components_()

    output:: 

        list, error (initial step) per parameter of the component

    used in tools.add_step_limits
    """

    from mujpy.tools.tools import _available_components_ 
    available_components = _available_components_()
    #print(component,available_components)
    k = [item['name'] for item in available_components].index(component)
    return [pardict["error"] for pardict in available_components[k]['pardicts']] 

def _limits_(component):
    """
    suggested limits for each mumodel component parameter

    inputs:: 

        mucomponent name, as in _available_components_()

    output:: 
    
        list of lists, limits [low, high], per parameter of the component

    used in tools.add_step_limits
    """

    from mujpy.tools.tools import _available_components_ 
    available_components = _available_components_()
    name = [item['name'] for item in available_components].index(component)
    return [pardict["limits"] for pardict in available_components[name]['pardicts']] 

def _pospar_(component):
    """
    pospar, True or False for each mumodel component parameter

    inputs:: 

        mucomponent name, as in _available_components_()

    output:: 

        list, a bool per parameter of the component

    used in tools.add_step_limits
    """

    from mujpy.tools.tools import _available_components_ 
    available_components = _available_components_()
    #print(component,available_components)
    name = [item['name'] for item in available_components].index(component)
    pardicts = []
    for pardict in available_components[name]['pardicts']:
        p = True if 'pospar' in pardict else False
        pardicts.append(p)
    return pardicts

def add_step_limits(model_in):
    """
    add error, limits [and pospar] to pardicts of model_in

    sequential fits A1, A20, B1, B20 assumed, input::

        model_in, dashboard['model_guess'], or any equivalent list
            model_in must pass invalid_err_lim test.
            pardicts must contain keys 'name','value','flag','function'

    output:: 
    
        model, model_in deepcopy, supplemented by 'error', 'limits' [, 'positive_parity']
        
    used in mudashed
    """

    from copy import deepcopy
    from mujpy.tools.tools import _errors_, _limits_,_pospar_,invalid_err_lim
  
    model = deepcopy(model_in)   
    # these lists contain all parameter values in the dashboard, including their error steps and limits

    for component in model:
        #values = _values_(component['name']) 
        steps = _errors_(component['name'])             
        limits = _limits_(component['name'])
        pospar = _pospar_(component['name'])
        for j,pardict in enumerate(component['pardicts']):
            pardict['error'] = steps[j]                  
            pardict['limits'] = limits[j]
            if pospar[j]: # only True is added
                pardict['positive_parity'] = pospar[j]
    return model
   
def _available_components_():
    """
    returns a list of template dictionaries (one per fit component):

    magic retreival from mucomponents mumodel class.
    Each dictionary contains:: 
    
        'name'
        'pardicts' = list of parameter dictionaries, 
            iminuit keys: 
                'name',
                'error,  initial step
                'limits'
                    [None,None] uncostrained pars A,B,φ,λ
                    [0,None] positive parity pars Δ,σ
                             positive defined parameters 'α','β','Λ','ν'
                             (possibly A)
                    [0,0] for fake parameter (BL)

    used in mufit and mudashed
    """

    from mujpy.mucomponents.mucomponents import mumodel
    from iminuit import describe
    # ({'name':'bl','pardicts':[{'name':'A','error':0.01,'limits'[None,None]},
    #                              {'name':'λ','error':0.01,'limits'[None,None]}}, 
    #                              ...)
   
    available_components = [] # generates the template of available components.
    for name in [module for module in dir(mumodel()) if module[0]!='_']: # magical extraction of component names
        pars = describe(mumodel.__dict__[name])[2:]            #  [12:] because the first two arguments are self, x
        _pars = [] 
        # print('pars are {}'.format(pars))
        attrib = getattr(mumodel,name)
        tip = attrib.__doc__
        positive_defined = ['α','β','Λ','ν']
        positive_parity = ['Δ','σ']
        for parname in pars:
        # parname, error, limits
        # In this template only
        #   {'name':'amplitude','error':0.01,'limits':[0, 0]}
        # parameter name will get a label later 
            error, limits = 0.002, [None, None] # defaults for 'A', 'λ', 'Γ'
            if parname == 'B' or parname == 'Bd': error = 0.05
            if parname == 'BL': error, limits = 0, [0,0]
            if parname == 'φ': error = 1.0
            if parname in positive_defined+positive_parity: limits = [0., None]
            # add here special cases for errors and limits, e.g. positive defined parameters
            if parname in positive_parity:
                _pars.append({'name':parname,'error':error,'limits':limits,'positive_parity':True})
            else:
                _pars.append({'name':parname,'error':error,'limits':limits})
        available_components.append({'name':name,'pardicts':_pars,'tip':tip})
    # [available_components[i]['name'] for i in range(len(available_components))] 
    # list of just mucomponents method names
    return available_components

def get_nruns(the_suite):
    """
    get nrun strings from loaded suite instance

    Used in mufitplot
    """
    nruns = []
    for k,run in enumerate(the_suite._the_runs_):
        nruns.append(str(run[0].get_runNumber_int()))
    return nruns
 
def check_pardicts(dashboard,groups):
    """
    looks for a few pardicts inconsistencies

    input::

        dashboard (full dict)
        groups (suite.groups)

    output::

            kc, kp, kg indices of failing component, parameter, group 

    checks that::

        flag is not '=' for global parameters
             is '=' for model parameters in global fits
             is '=' if function or function_multi are active
             is '=' for model parameters with non empty function
        name is not empty and not duplicate
        function is not empty for model parameter flag '='
        len of any 'function_multi' list is same as len(groups)
        model contains either 'function' or 'function_multi' (pops the empty one)
        [string valid algebra is pre-checked by muvalid]

    called only in mufit._dash_load_ (mudashed.build_dashboard_from_widgets checks from widgets) 
    """

    from numpy import array
    if "model_guess" not in dashboard:  return 0,0,0, "Fatal, missing model_guess in dashboard"  
    model = dashboard["model_guess"]
    model_pardicts = [pardict for component in model for pardict in component['pardicts'] if pardict['flag'] in ['~','!']]
    n_par = len(dashboard['globpardicts_guess']) if 'globpardicts_guess' in dashboard else len(model_pardicts)
    #           min_pars used in 'function'/'function_multi' of model are either len(dashboard['globpardicts_guess']
    #                                                                     or len model_pardicts
    #p = linspace(.1,2.0,n_par) # mock p values for evaluated 'function'/'function_multi' strings
    # an algebra check substituting p[k] with digit k is already performed by muvalid in mudashed.build_dashboard_from_widgets

    # local fits min_pars coincide with non '=' model parameters 
    if 'globpardicts_guess' in dashboard:
        if len(groups)>1: # expect at least one function_multi
            function_multi_in_model = [
                    'function_multi' in pardict.keys() 
                    for component in dashboard['model_guess'] 
                    for pardict in component['pardicts']
                    ]
            if not any(function_multi_in_model):
                error = ('Global fit with more groups\nNo ";" in model functions(')
                return -1,-1,-1, error
            else:
                for component in dashboard['model_guess']:
                    for pardict in component['pardicts']:
                        if 'function_multi' in pardict.keys(): 
                            if len(groups)!=len(pardict['function_multi']):
                                error += ('Global fit, model {component["name"]} {pardict["name"]}\nLess functions than groups')
                                return -1,-1,-1, error

        else:
            hash_in_globpardicts = [
                    pardict['flag']=='#' 
                    for pardict in dashboard["globpardicts_guess"]
                    ]
            if not any(hash_in_globpardicts):
                error += ('++++ Check C1 global parameters:\nsingle group and no hash flags')
                return -1,-1,-1, error


    # global fits minuit parameters coincide with globpardicts, i
        names, values = [], []
        for kp, pardict in enumerate(dashboard['globpardicts_guess']):
            if pardict['flag'] == '=': 
                error = f"++++ Check global parameters, '=' flag({kp}) not allowed"
                return -1, kp, -1, error
            name = pardict['name']
            value = pardict['value']
            if name == "":
                error = f"++++ Check global parameters, empty name {kp}"
                return -1, kp, -1, error
            if name in names:
                k = names.index(name)
                error = f"++++ Check global parameters, duplicate name {k} and {kp} "
                return -1, kp, -1, error
            names.append(name)
            values.append('value')
            if all(array(values)==0): return -1,-1,-1, "Forgot to set global parameters values, all zero!" 

        # this is model for a global fit, only flag '=' is allowed
        for kc, component in enumerate(model):
            for kp,pardict in enumerate(component['pardicts']):
                if pardict['flag'] != '=':
                    error =f"Global fit, only '=' model flags allowed\n{component['name']} {pardict['name']} flag is {pardict['flag']}"
                    return kc, -1, -1, error

                if 'function' in pardict.keys() and len(pardict['function']): # exists and is not empty
                    kgroup = 0 # default
                    if 'function_multi' in pardict.keys() and len(pardict['function_multi'][0]):
                        error = f"{component['name']} {pardict['name']} has 'function' AND 'function_multi' in dashboard\n++++ Mutually exclusive!"
                        return kc, -1, -1, error
                    pardict.pop('function_multi',None) # make sure no empty 'function_multi' keys exist

                elif 'function_multi' in pardict.keys() and len(pardict['function_multi'][0]):
                    pardict.pop('function',None) # make sure no empty 'function' is left from manual editing
                    if len(pardict['function_multi']) != len(groups):
                        error = f"{component['name']} {pardict['name']} function must be ngroup ';'-separated strings"
                        return kc, -1, len(groups), error

                else:
                    error = f"Model {component['name']} {pardict['name']} not defined\nMissing model function in global fit"
                    return kc, -1, -1, error

    else: # local fit, one run / group at a time
        kgroup = 0 # default
        for kc,component in enumerate(model):
            for kp,pardict in enumerate(component['pardicts']):
                #if pardict['flag'] == '=':
                if 'function' in pardict.keys() and len(pardict['function']):
                    if pardict['flag'] != '=': return kc, kp, kgroup, f"Model {component['name']} {pardict['name']} function is {pardict['function']} but flag is {pardict['flag']}\n"
                elif pardict['flag'] == '=':
                    error = f"Missing or empty function in model {component['name']} {pardict['name']}"
                    #error += f"\ndebug glob {'globpardicts_guess' in dashboard}" 
                    return kc, kp, kgroup, error

    return -1,-1,-1, "" # none has failed the syntax check

  
"""
###############################################################################
# mufit tools:
# int2min methods: generate guess values, errors, fixed, limits, names, pospar
#                  for minuit parameters
#   int2min :               value, errors etc for Minuit, model_guess directs the fit
#   int2min_global :        same when globpardicts are Minuit parameters
#   int2fft :               needs refurbishing
#   int2_method_key:        generates components for mumodel _load_ fit function
#   int2_global_method_key  same for globpardicts driven cases
#   min2int:                from minuit parameters to model_guess parameters
#   min2int_global:         same for globpardicts driven case
###############################################################################
"""

def _nparam(model):
    """
    return numbers of internal, minuit and free ('~'] parameters

    input:: 

        dashboard['model_guess']
    
    output::
    
        ntot, nmintot, nfree
    
    used in tools.int2min, mufit
    """

    number_components = len(model)
    ntot = sum([len(model[k]['pardicts']) 
                                 for k in range(number_components)]) # total number of component parameters
    flag = [pardict['flag'] for component in model for pardict in component['pardicts']]
    nmintot = ntot - sum([1 for k in range(ntot) if flag[k]=='=']) # ntot minus number of functions 
    nfree = nmintot - sum([1 for k in range(ntot) if flag[k]=='!']) # ntot minus number of fixed parameters 
    return ntot, nmintot, nfree
    

def int2min(dashboard,runs,guess=True):
    """
    returns values, errors, fixed, limits, names, pospar to initialize Minuit A1 A20 B1 B20 & calib
    
    input::

        dashboard,  dicts structure
        runs,       not used, for compatibility with int2min_global

    ``**kwargs`` = default::

        guess = True,   use "model_guess"
                False   use "model_results" 
    
    output:: 

        a list of lists:  
            values: minuit parameter values, either guess of result
            errors: their steps/stds
            fixed: True/False for each
            limits: [low, high] limits for either or [None,None]  
            names: name of parameter 'x_label' for each parameter
            pospar: parameter that is positive parity, 
                e.g. s in e^{-(s*t)^2/2}
    
    used in mufit, mufitplot
    """

    # no globpardicts, Minuit performs a 1d asymmetry fit 
    from mujpy.tools.tools import _nparam

    model = dashboard['model_guess'] if guess or 'model_results' not in dashboard.keys() else dashboard['model_results']
    dum, ntot, dum  = _nparam(model)
    
    positive_parity = ['Δ','σ']                                                    
    #####################################################
    # the following variables contain the same as input #
    # parameters to iMinuit, removing '='s (functions)  #
    #####################################################
    
    val, err, fix, lim = [], [], [], []           
    names = []
    pospar = [] # contains index of positive parity parameters, to rerun with no limits

    for component in model:  # scan the model components
        label = component['label']
        for k,pardict in enumerate(component['pardicts']):  # list of dictionaries
            if pardict['flag'] != '=': #  skip functions, only new minuit parameters
                if pardict["name"] in positive_parity: pospar.append(k)
                if pardict['flag'] == '~':
                    fix.append(False)
                elif pardict['flag'] == '!':
                    fix.append(True)
                val.append(float(pardict['value']))
                names.append(pardict['name']+'_'+label) 
                err.append(float(pardict['error']))
                lim.append(pardict['limits'])

    return val, err, fix, lim, names, pospar

def int2min_global(dashboard,runs,guess=True):
    """
    returns values, errors, fixed, limits, names, pospar to initialize Minuit C1 C2 A21 B21 & calib
     
    input::

        dashboard,  dict structure
        runs,       list of lists of run numbers (strings)

    output::

        val, err, fix, lim, nam, pospar: 
            ordered lists of N globpardicts, plus minuit parameters in internal order
                replicas of groups of the M "#" parameters, in internal precedence, 
                ("_"+runs[0] is added to the M "#" parameter names) 
                    for runs[1:] with "_"+runs[k] added to name
            in total: min_par = N-M+len(runs)*M minuit parameters (not an output)
    
    Works for any global fits & for their calib.
    Used in mufit
    """

    # C1 C2 have hashes, A21 and B21 do not, B21 is ok if runs is sliced to one (at a time) 

    # positive_parity = ['Δ','σ']  # not used
    val, err, fix, lim, nam, pospar = [], [], [], [], [], []           

    # first scan globpardicts and model "#" parameters
    pardicts = dashboard["globpardicts_guess"] if guess or not "globpardicts_result" in dashboard.keys() else dashboard["globpardicts_result"]

    # model = dashboard["model_guess"] if guess or not "model_result" in dashboard.keys() else dashboard["model_result"]

    # scan pardicts and add their val, err, fix, lim, nam, pospar to the list
    hash_parameter_id = []
    min_par = len(pardicts)
    for k_internal,pardict in enumerate(pardicts): # k_internal is the internal order (same of dash) 
        if 'flag' not in pardict.keys():
            pardict['flag'] = '~'
        # set defaults if not set and check lists
        if type(pardict['value']) is list:
            first_value = pardict['value'][0]
            if len(pardict['value']) < len(runs):
                last_value = pardict['value'][-1]
                for j in range(len(pardict['value']),len(runs)):
                    pardict['value'].append(last_value)
        else:
            first_value = pardict['value']
        val.append(first_value)
        if 'limits' not in pardict.keys():
            pardict['limits'] = [ None, None ]
        if 'error' not in pardict.keys():
            pardict['error'] = first_value/20. if first_value else 0.1
        errstd = 'error' if guess else 'std'
        if type(pardict[errstd]) is list:
            first_error = pardict[errstd][0]
            if len(pardict[errstd]) < len(runs):
                last_error = pardict[errstd][-1]
                for j in range(len(pardict[errstd]),len(runs)):
                     pardict[errstd].append(last_error)
        else:
            first_error = pardict[errstd]
        if 'positive_parity' in pardict.keys(): 
            if pardict['positive_parity']:
                pospar.append(k_internal)
                pardict['limits'][0] = 0. 
                    
        err.append(pardict[errstd])
        lim.append(pardict['limits'])
        if pardict['flag'] in ['~','!']:
            nam.append(pardict['name'])
            if pardict['flag'] == '!':
                fix.append(True)
            else:
                fix.append(False)
        elif pardict['flag'] == '#': # for A21, B21 fits this is never the case and leaves hash_parameter_id empty
            nam.append(pardict['name']+'_'+runs[0][0])
            hash_parameter_id.append(k_internal)
            fix.append(False)
        else: # 'flag' is an unidentified character
            return False,_,_,_,_,_,_     

# now scan the other runs
    for krun,run in enumerate(runs[1:]): # run is a list of run number strings
        # the loop is skipped for A21, B21

        krun += 1 # first '#' minuit parameter is already allocated with userpars
        for k_internal in hash_parameter_id:
            if type(pardicts[k_internal]['value']) is list:
                value = pardicts[k_internal]["value"][krun]
            else:
                value = pardicts[k_internal]["value"]
            # either list of guess values, one per run, or single guess value 
            name = pardicts[k_internal]["name"]+'_'+run[0]
            keys = pardicts[k_internal].keys()
            err_std = 'error' if guess or 'std' not in keys else 'std'
            if type(pardicts[k_internal][err_std]) is list:
                errstd = pardicts[k_internal][err_std][krun]
            else:
                errstd = pardicts[k_internal][err_std]
            limits = pardicts[k_internal]['limits']
            fix.append(False) # can only be not-fixed 
            if 'positive_parity' in keys: 
                pospar.append(min_par)
            val.append(value)
            nam.append(name)
            err.append(errstd)
            lim.append(limits)
            
            min_par += 1 # increment after, final min_par is number of minuit parametersi

    return val, err, fix, lim, nam, pospar # all simple lists of sequential parameters, minuit order 
   
##################################
# method and key methods: provide component methods 
#                           and parameter key for eval(key) in _add_
#   int2_method_key :                single run single group 
#   int2_global_method_key :         single run multi group
#   int2_multirun_grad_method_key :  same with grad

def int2_method_key(dashboard,the_model,nruns):
    """
    returns method_key = [[method [keys ...]], ...] -> mumodel._load_, for A1, A20, B1, B20 fits & their calib

    input::

       dashboard,   dict structure 
       the_model,   mumodel instance (not necessarily loaded)
       nruns,       unused here, for homogeneity with int2_global_model_key
    
    output::

        list of lists, each inner list, in model component order, contains
            method, a mumodel component method,
                for the use of mumodel._add_
            keys, a list of as many lambda functions as the parameters of the component
                which hard code the translated "function" string for fast evaluation.

    This function applies tools.translate, remaps parameter numbers in formulas::

        dashboard "function" is written in terms of 
            internal parameter indeces,
        while iminuit parameter index must skip 
            shared, i.e. formula-determined ('=') parameters

    Used in mufit, mufitplot
    """

    from mujpy.tools.tools import translate, set_key

    model_guess = dashboard['model_guess']  # guess surely exists and model is the same

    ntot = sum([len(model_guess[k]['pardicts']) for k in range(len(model_guess))]) # max nint >= max nmin
    lmin = [] # initialize the minuit parameter index of dashboard function indices 
    nint = -1 # initialize the number of internal parameters
    nmin = -1 # initialize the number of minuit parameters
    method_key = []
    function = [pardict['function'] for component in model_guess for pardict in component['pardicts']]
    for k in range(len(model_guess)):  # scan the model
        name = model_guess[k]['name']
        is_al = name=='al'
        bndmthd = None if is_al else the_model.__getattribute__(name) 

        keys = [] # keys are appended also for 'al' (never used)
        flag = [item['flag'] for item in model_guess[k]['pardicts']]
        for j,pardict in enumerate(model_guess[k]['pardicts']): 
            nint += 1  # internal parameter incremente always   
            if flag[j] == '=': #  function is written in terms of nint
                # nint must be translated into nmin 
                string = translate(lmin,pardict['function']) # here is where lmin is used
                if not string: # there was a exception in translate, stopping the fit
                    return False
                # translate substitutes lmin[n] where n is the index read in the function (e.g. p[3])
                # n is the parameter index but previous indices may also be "=", i.e. not in the minuit indices
                key_as_lambda = set_key(string) # NEW! calculates simple functions and speedup
                keys.append(key_as_lambda) # the function key in keys will be evaluated, key(p), inside mucomponents
                lmin.append(ntot) # an illegal index, cannot exceed ntot-1
            else:# flag[j] == '~' or flag[j] == '!'
                nmin += 1
                key_as_lambda = set_key('p['+str(nmin)+']') # NEW! calculates simple functions and speedup
                keys.append(key_as_lambda) # the function key in keys will be evaluated, key(p), inside mucomponents
                lmin.append(nmin) # 
                # isminuit.append(True)
        method_key.append([bndmthd,keys]) 
    return method_key

def int2_global_method_key(dashboard,the_model,nruns):
    """
    returns method_key = [[method [keys ...]], ...] -> mumodel._load_, for A21, B21, C1, C2 fits & their calib

    input::

        dashboard,  dict structure
        the_model,  instance of mumodel
        nruns,      len(runs) in fit slice (not suite!), 
        ngroups,    from dashboard "function_multi"

    output::

        [method, keys] -> mumodel._add_
                method is nfunc(t,*par) with pars list: 
                    -> model._add_, producing
                    2d vector nfunc(t,*par) by cstack, 
                        pars list of lists for A21, B21, C1 fits
                    3d vector nfunc(t,*par) by ccstack, 
                        pars list of lists of lists for C2 fits

    e.g. a simple mumodel.bl(t,A,λ) fit for runs [['252'],['253'],['254']], two groups::

        with userpars A1, A2 '~', and  λ '#'
        produces a 3d method whose arguments are
            (t,[[[A1,λ_252],[A2,λ_252]],[[A1,λ_253],[A2,λ_253]],[[A1, λ_254],[A2, λ_254]])
                run0 gr0        gr1     run1 gr0       gr1      run3 gr0        gr1        
        encoded key strings that a lambda function implements 
            the run-list of group-lists of strings from "function", "function_multi" 
            with run-specific minuit parameters for λ '#'
        
        calls relocate_keys to sort the lambda functions

    Used in mufit
    """

    from mujpy.tools.tools import function_multi_in_components, ccstack, cstack, nostack
    from mujpy.tools.tools import relocate_keys
    #from numpy import array, array_equal

    ################################################################
    # New unified global scheme: A21, B21, C1, C2 + calib versions #
    #                                                              #
    #    minuit parameters are globpardicts (guess or _results)    #
    #         flag =  '~' global                                   #
    #                 '!' fixed                                    #
    #                 '#' local, replicated for each run           #
    #    model parameters all have '=' flag,                       #
    #                               either function or f_multi     #
    #      (when k_int, k'_int are '#' local userpars              #
    #        strings can only be 'p[k_in]'  (function)             #
    #        or ['p[k_int]','p[k'_int]',...] (function_multi)      #
    #      more complex functions only refer to global userpars)   #
    ################################################################

    model = dashboard['model_guess'] # same model as for '_results'
    mask_function_multi = function_multi_in_components(dashboard)# True for function_multi, False otherwise
    pardicts = [pardict for component in model for pardict in component['pardicts']]
    ngroups = len(pardicts[mask_function_multi.index(True)]['function_multi']) if sum(mask_function_multi) else 1 # counts groups
    # dofit_ must check that the global multigroup fits do have at least one 'function_multi'
    stack = ccstack if nruns > 1 and ngroups > 1 else cstack if nruns > 1 or ngroups > 1 else nostack 
    bndmthd = {} # to load the [name] key
    method_key = []
    relkeys = relocate_keys(dashboard,nruns,ngroups)
    for kc,component in enumerate(model):  # scan model components  
        name = component['name'] # must mnatch those in mucomponents
        is_al = name=='al'
        bndmthd[name] = None if is_al else lambda x,*pars, name=name : stack(the_model.__getattribute__(name),x,nruns,ngroups,*pars)
        # A21, B21, C1, C2
        if nruns >1 and ngroups > 1: # C2 needs a run list of group lists of parameter lists for component kc
            # keys = [[keygroup[kc]] for keyrun in relkeys for keygroup in keyrun]
            keys = [[keygroup[kc] for keygroup in keyrun] for keyrun in relkeys]
        #elif ngroups > 1: # A21 or B21, same fit, need a group list of parameter lists for component kc
        #    keys = [keygroup[kc] for keygroup in relreys]
        #elif nruns > 1: # C1 needs a run list of parameter lists for component kc
        #    keys = [keyrun[kc] for keyrun in relkeys]
        else:
            keys = [k[kc] for k in relkeys] # k stands for keygroup (A21 or B21) or keyrun (C1)
        method_key.append([bndmthd[name],keys]) # vectorialized method, with keys 
    return method_key

def relocate_keys(dashboard,nruns,ngroups):
    """
    activates keys for function or function_multi strings in global fits

    input::

        dashboard,  dict structure
        nruns,      number of runs in fit slice
        ngroups,    number of groups in suite
    
    output::

        keys        list of ... lists (list_depth 2 for A21, B21, C1, or 3, for C2)
    
    Called by tools.int2_global_method_key
    """

    from mujpy.tools.tools import  translate, get_indices, set_key

    model = dashboard['model_guess'] # same model as for '_results'
    globpardicts = dashboard['globpardicts_guess'] # same as '_results'
    mask_hash =  [pardict['flag'] == '#' for pardict in globpardicts] # True for flag = "#", they also must have either function of function_multi strings
    hash_indices = [k for k,m in enumerate(mask_hash) if m] # e.g. 3,5 if userpar[3,5] are hash user parameters]
    hash_strings = [str(k) for k in hash_indices]
    #print('mufit int2_global_method_key hash_indices = {}'.format(hash_indices))
    khash = len(globpardicts) # index for the next minuit parameter, the first nhash being userparameters
    lmin = list(range(khash)) # initially just the indices of the userparameter


    if nruns >1 and ngroups > 1: # C2
        keys = []
        for krun in range(nruns):
            keygroup = []
            store = []
            for kgroup in range(ngroups):
                keycomp = []
                #print('mufit int2_global_method_key -------------- krun kgroup {} {}'.format(krun,kgroup))
                for kc,component in enumerate(model):  # scan model components  
                    # nintcomp = nint # increments nintcomp for next component
                    key = []
                    for pardict in component['pardicts']:
                        string = pardict["function"] if "function" in pardict.keys() else pardict["function_multi"][kgroup]
                        # string is either 'p[k1]' or e.g. '(1-p[k1)*p[k2])]
                        ind_strings =  get_indices(string)
                        #print('string is {}'.format(string))
                        if krun!=0: # skip krun=0, already in userpars, doesn't need translation
                            ind = [int(k) for k in ind_strings] # substitute the indices of the first run
                            for k in ind: 
                                if k in hash_indices: # a hash parameter
                                    #print('mufit int2_g k, lmin[k], khash] {},{},{}'.format(k, lmin[k],khash)) 
                                    if not k in store: 
                                        lmin[k] = khash # update lmin for this translation
                                        store.append(k)
                                        khash += 1 # increment after encoding, finishes with khash = number of minuit parameters
                                    string = translate(lmin,string) # substitutes nhash, encoded in lmin to k_internal 
                                    #print('translated string is {}'.format(string))
                                    if not string: # there was a exception in translate, stopping the fit
                                        return False
                        key_as_lambda = set_key(string) # key(p), non hash is encoded as is
                        key.append(key_as_lambda) # key are for all parameters of component kc
                    keycomp.append(key) # over components
                keygroup.append(keycomp)
            keys.append(keygroup)
    elif ngroups>1: # A21 or B21 no hash parameters
        keys = []
        for kgroup in range(ngroups):
            keycomp = []
            #store = []
            for kc,component in enumerate(model):  # scan model components  
                # nintcomp = nint # increments nintcomp for next component
                key = []
                for pardict in component['pardicts']:
                    string = pardict["function"] if "function" in pardict.keys() else pardict["function_multi"][kgroup]
                    key_as_lambda = set_key(string) # key(p), non hash is encoded as is
                    key.append(key_as_lambda) # for all parameters of component kc
                keycomp.append(key) # over components
            keys.append(keycomp) # over runs
    elif nruns > 1: # C1, pure hash translation
        keys = []
        for krun in range(nruns):
            keycomp = []
            store = []
            for component in model:  # scan model components  
                # nintcomp = nint # increments nintcomp for next component
                key = []
                for pardict in component['pardicts']:
                    string = pardict["function"]
                    # string is either 'p[k1]' or e.g. '(1-p[k1)*p[k2])]
                    ind_strings =  get_indices(string)
                    #print('string is {}'.format(string))
                    if krun!=0: # skip krun=0, already in userpars, doesn't need translation
                        ind = [int(k) for k in ind_strings] # substitute the indices of the first run
                        #print('mufit int2_global_method_key ind = {}'.format(ind))
                        for k in ind: 
                            if k in hash_indices: # a hash parameter
                                #print('mufit int2_g k, lmin[k], khash] {},{},{}'.format(k, lmin[k],khash)) 
                                if not k in store: 
                                    lmin[k] = khash # update lmin for this translation
                                    store.append(k)
                                    khash += 1 # increment after encoding, finishes with khash = number of minuit parameters
                                string = translate(lmin,string) # substitutes nhash, encoded in lmin to k_internal 
                                if not string: # there was a exception in translate, stopping the fit
                                    return False
                    #print('tools int2_global_method_keys krun {} string {}'.format(krun,string))
                    key_as_lambda = set_key(string) # key(p). non hash is encoded as is
                    key.append(key_as_lambda) # for all parameters of the component
                keycomp.append(key) # for all components of the model
            keys.append(keycomp) # for all runs 
    return keys

def spec_prec(a):
    """
    selects precision based in {:.nf} by n = msd of input float a

    input::

        a,      float with finite number of decimal digits

    output::
        
        n,      format integer in {:.nf} 
                    0 for a > 1.0
                    1 for 1.0 > a >= 0.1
                    2 for 0.1 > a >= 0.01 etc.
    
    Used by mufit
    """
    import numpy as np
    return int(abs(min(0.,np.floor(np.log10(abs(a)))))) 
   
def get_indices(func):
    """
    input 
      func is a user string function, e.g. 'p[0]*p[2]'
    output
      list of (string) indices found in the string, 
      in between 'p[' and ']', e.g. '0','2'

    Used by tools int2_method_key, int2_global_method_key, diffunc (grad), relocate_keys, read_pardict_from_widgets
    """
    from mujpy.tools.tools import findall
    return [func[i:j] for (i,j) in zip([k+1 for k in findall('[',func)],[l for l in findall(']',func)])]

def set_key(string):   
    """
    codes string, e.g. for p=[0.1,0.2,0.3], key = set_key('p[2]'), key(p) produces 0.3

    input:: 

        string, function from dashboard json, edited in mudashed
            e.g. 'function':'p[0]*(0.5+1/pi*arctan(p[2])'
            or mudashed widget text = 'p[0]*(0.5+1/pi*arctan(p[2])',
        for global fits: indices are already translated!  
    
    output::

        key, a python method, 
            that can be passed on to mumodel._add_ 
            key(p) evaluates the function 
            based on simple numpy function
    
    ipython test:: 

        from mujpy.tools.tools import set_key
        p = [1,2,3,4]
        key = set_key('p[2]')
        key(p)

        Out[] 3
    
    Used in tools relocate_keys, int2_multirun_grad_method_key, int2_method_keys
    """

    code = """
from numpy import cos, sin, tan, sinh, cosh, tanh, log, pi, exp, sqrt, real, abs, arctan
def foo():
"""
    string = "    key = eval('"+'lambda p: '+string +"')"
    # print('string ={}'.format(string))
    code = code + string + """
    return key
"""
    # print('code = {}'.format(code))
    exec(code,globals(),globals())   # foo is defined by executing code
    return eval('foo()') # key = set_key('p[2') when p = [10,11,12,13], key(p) returns 12  

def chi2std(nu):
    """
    computes 1 std for least square chi2
    
    Used in mufit
    """
    import numpy as np
    from scipy.special import gammainc
    from scipy.stats import norm
    
    mm = round(nu/4)              
    hb = np.linspace(-mm,mm,2*mm+1)
    cc = gammainc((hb+nu)/2,nu/2) # see mulab: muchi2cdf(x,nu) = gammainc(x/2, nu/2);
    lc = 1+hb[min(list(np.where((cc<norm.cdf(1))&(cc>norm.cdf(-1))))[0])]/nu
    hc = 1+hb[max(list(np.where((cc<norm.cdf(1))&(cc>norm.cdf(-1))))[0])]/nu
    return lc, hc

def init_csv_row(filespec, the_run, group = False):
    """
    writes beginning of csv row with nrun T [T eT T eT] B

    input::

        filespec,   data mime to identify facility
        the_run,    this run instance

    ``**kwarg`` = default::

        group = False   else stringify(group)
                            is added as last column

    Updated for ISIS, updated for bin, mdu, MusrRoot (all return sample, not cryo)
    Used in mufit
    """

    import re
    nrun = str(the_run.get_runNumber_int())
    #print('tools init_csv_row nrun {}'.format(nrun))
    Bstr  = the_run.get_field()
    orient = the_run.get_orient()
    try:
        Bstr = '{:.1f}'.format(float(Bstr[:Bstr.index('G')])/10)
    except:
        Bstr = '{:.1f}'.format(float(Bstr)/10)
    pattern = r"-?\d+(?:\.\d+)?"
    orient = re.findall(pattern, orient)
    orient = '' if not orient else orient[0]
    filespecs = ['bin','mdu','oot'] 
    if filespec in filespecs:
    #    TsTc, eTsTc = the_run.get_temperatures_vector(), the_run.get_devTemperatures_vector()
    #    n1,n2 = spec_prec(eTsTc[0]),spec_prec(eTsTc[1]) # calculates format specifier precision
    #    form = '{},{:.'+'{}'.format(n1)+'f},{:.'+'{}'.format(n1)
    #    form += 'f},{:.'+'{}'.format(n2)+'f},{:.'+'{}'.format(n2)+'f},{:.0f},'
    #    if group:
    #        form += '{},'
    #        return form.format(nrun, TsTc[0],eTsTc[0],TsTc[1],eTsTc[1], float(Bstr[:Bstr.find('G')]),group)
    #    else:
    #        return form.format(nrun, TsTc[0],eTsTc[0],TsTc[1],eTsTc[1], float(Bstr[:Bstr.find('G')]))
    #elif filespec=='oot': # oot is the last 3 chars of 'root'!
        TsTc, eTsTc = the_run.get_temperatures_vector(), the_run.get_devTemperatures_vector()
        n1 = spec_prec(eTsTc[0])
        form = '{},{:.'+f'{n1}f'+'},{:.'+f'{n1}f'+'},{},{},'
        if group:
            form += '{},'
            return form.format(nrun, TsTc[0],eTsTc[0],Bstr,orient,group)
        else:
            return form.format(nrun, TsTc[0],eTsTc[0],Bstr,orient)

    elif filespec=='nxs':
        Ts = the_run.get_temperatures_vector()
        form = '{},{:.1f},{},{},' 
        if group:
            form += '{},'
            return form.format(nrun, Ts[0], Bstr,orient,group)
        else:
            return form.format(nrun, Ts[0], Bstr,orient)
   
def chi2_csv(chi2,lowchi2,hichi2,alpha,offset):
    """
    composes last part of a run csv row
    
    input::

        chi2,       float, reduced chi2
        chi2-sdt,   float, lower limit
        chi2+sdt,   float, upper limit
        alpha,      float
        offset,     relative first good bin, string

    output::

        row,    final csv row portion with input + timestring
    
    Used by mufit
    """
    from time import localtime, strftime
    
    #echi = min(chi2-lowchi2,hichi2-chi2) # was max
    n1=3   #n1 = spec_prec(echi) # calculates format specifier precision
    form = '{:.'+'{}'.format(n1)+'f},{:.'+'{}'.format(n1)+'f}'
    form += ',{:.'+'{}'.format(n1)+'f}'
    row = form.format(chi2,lowchi2,hichi2)
    if isinstance(alpha,list):
        for a in alpha:
            row += ',{:.4f}'.format(a)
    else:
        row += ',{:.4f}'.format(alpha)
    row += ',{},{}'.format(offset,strftime("%d.%b.%H:%M:%S", localtime()))
    return row

def write_csv(header,row,the_run,file_csv,filespec,scan=[None]):
    """
    writes a row onto csv, finding the right location or a new file

    input::

        header,     the model-specific csv header 
                        compare with csv file
        row,        the line to be added to the csv file
        the_run,    run instance 
                        (first one for added runs)
        file_csv,   full path/filename to csv file 
        filespec,   'bin', 'mdu', root, or 'nsx'
        scan,       'Run''T[K]', 'B[mT]', 'Orient' or [None]

    output::

        two strings to write on logs
            first is normally skipped
    
    writes a new file if csv does not exist or is incompatible
    & updates the ~ version.

    Used by mufit
    """
    from mujpy.tools.tools import get_title
    import os
    import re
    from datetime import datetime

    nrun = int(re.split(" |,|, ",row)[0])
    now = datetime.now()
    dt_string = now.strftime("%d/%m/%Y %H:%M:%S") 
    scan_kind = scan[0] if scan else None

    if scan_kind in (None, 'R'):
        csv_index = 0
    elif scan_kind == 'T':
        csv_index = 1
    elif scan_kind == 'B':
        csv_index = 3
    else:  # Orientation.
        csv_index = 4
    # missing 'O' for orient
    rowvalue = float(re.split(" |,|, ",row)[csv_index]) # also nrun is transformed into float 

    if os.path.isfile(file_csv):
        try: # the file exists
            lineout = [] # is equivalent to False
            with open(file_csv,'r',encoding='utf-8') as f_in:
                notexistent = True # assume row yet non-existent fit
                for nline,line in enumerate(f_in.readlines()):
                    if nline==0:
                        if header!=line: # different headers, use more recent
#                           warn = '**** write_csv\n{}\n{}\n'.format(header,line)
                            raise # exits this try 
                        else:
                            lineout.append(header)
                            checkgroup =[x for x, g in enumerate(re.split(" |,|, ",header)) if g.find('group')+1]
                    elif float(re.split(" |,|, ",line)[csv_index]) < rowvalue: # reinsert older fit
                        lineout.append(line)
                    elif float(re.split(" |,|, ",line)[csv_index]) == rowvalue:
                        if checkgroup: 
                            if re.split(" |,|, ",line)[checkgroup[0]]== re.split(" |,|, ",row)[checkgroup[0]]:
                                lineout.append(row) # substitute existing fit, multigroup sequential
                                notexistent = False
                            else:
                                lineout.append(line) # reinsert older fit, multigroup sequential
                        else:
                            lineout.append(row) # substitute existing fit, singlegroup
                            notexistent = False
                    else: 
                        if notexistent:
                            lineout.append(row) # insert before last existing fit
                            notexistent = False
                        lineout.append(line) # insert all other existing fits
                if notexistent:
                    lineout.append(row) # append at the end
                    notexistent = False
            with open(file_csv,'w',encoding='utf-8') as f_out:                 
                for line in lineout:
                    f_out.write(line)
            file_csv = file_csv[file_csv.rfind('/')+1:]
            strgrp0 = 'minuit parameters' if file_csv[0]=='U' else '--'  
            strgrp = re.split(" |,|, ",row)[checkgroup[0]] if checkgroup else strgrp0
            return 'Run {}: {} ***'.format(nrun,
                                           get_title(the_run)), '{} {}:  row added to {}'.format(nrun,strgrp,file_csv)

        except Exception as exc: # incompatible headers, save backup and write a new file
            #print('write_csv excetption: {}'.format(exc))
            os.rename(file_csv,file_csv+'~')
            with open(file_csv,'w',encoding='utf-8') as f:
                f.write(header)
                f.write(row)
            file_csv = file_csv[file_csv.rfind('/')+1:]
            return 'Run {}: {}'.format(nrun,
                    get_title(the_run)),'.  NEW file {} [backup in {}]'.format(
                                                                         file_csv,
                                                                         file_csv+'~')
            
    else: # csv does not exist
        #print('file {} not found'.format(file_csv))
        with open(file_csv,'w',encoding='utf-8') as f:
            f.write(header)
            f.write(row)
        file_csv = file_csv[file_csv.rfind('/')+1:]
        return 'Run {}: {} ***'.format(nrun,
                        get_title(the_run)),'.  Log in NEW {}'.format(file_csv)

     
def nostack(npfunc,x,nruns,ngroup,*pars):
    """
    mock stacking for 1d methods -> mumodel._add_
    
    input::
        
        npfunc,     numpy function with input (x,*argv)
        x,          dummy
        nruns,      dummy
        ngroups,    dummy
        pars,       dummy

        no need to pass args, mucomponents expect (x,*pars)

    output::

        npfunc, 1d method
    
    Used by tools.int2_global_method_key
    """

    return npfunc

def cstack(npfunc,x,nruns,ngroups,*pars):
    """
    vectorialize npfunc

    input::

        npfunc,     numpy function with input (x,*argv)
        x,          time
        nruns,      1 or >1
        ngroups,    >1 or 1 
        *pars,      list of lists of parameters, 
    
    output::

        npfunc_array
            npfunc_array.shape[0] = len(*pars)
            stacks vertically n replica of npfunc, 
                distributing parameters as in
                (x, *argv[i]) for each i-th replica 
    
    Used by tools.int2_global_method_key mufitplot
    """
    # cstack reproduces the parameter input of a component according to         
    # self._components_ = [[method,[key,...,key]],...,[method,[key,...,key]]], and eval(key) produces the parmeter value
    # where the outer list a replica of the same component method 
    # either over several groups (multigroup) or over several runs (multirun)
    # as of now this method does not work for the multirun multigroup userpar case (C2)

    from numpy import array #concatenate #try with A21 before replacing
    if nruns == 1:
        return array([npfunc(x,*par) for par in pars])
    else:
        return array([[npfunc(x,*par)] for par in pars])
 
def ccstack(npfunc,x,nruns,ngroups,*pars):
    """
    vectorialize npfunc
    
    input::

        npfunc,     numpy function with input (x,*argv)
        x,          time
        nruns,      >1
        ngroups,    >1 
        *pars,      list of lists of parameters, 
    
    output::

        npfunc_array
            npfunc_array.shape[0] = len(*pars[0])
            npfunc_array.shape[1] = len(*pars[1])
            npfunc_array(x,*argv).shape = (nruns,ngroups,x.shape[0])
            stacks vertically n replica of npfunc, 
                distributing parameters as in
                (x, *argv[i,j]) for each i-th j-th replica 

    Used by tools.int2_global_method_key mufitplot
    """
    # cstack reproduces the parameter input of a component according to         
    # self._components_ = [[method,[key,...,key]],...,[method,[key,...,key]]], and eval(key) produces the parmeter value
    # where the outer list a replica of the same component method 
    # either over several groups (multigroup) or over several runs (multirun)
    # as of now this method does not work for the multirun multigroup userpar case (C2)

    from numpy import array
    return array([[npfunc(x,*par) for par in parg] for parg in pars])

def min2int(dashboard,lastfit,krun,kgroup,nruns,ngroups):
    """
    returns names, values, stds, shared list of parameter lists for summary print_components

    input::

        dashboard,  dict structure
        lastfit,    Minuit instance, after migrad
            next four unused, for homogeneity with _global [unused, can be removed]
        krun,       index of run in suite._the_runs_
        kgroup,     index of group in suite.grouping
        nruns,      slice dimension[0]
        ngroups,    slice dimension[1]
       
    model_guess parameter output:: 

        names      component list of parameter lists of names
        values_out component list of parameter lists of values 
        errors_out component list of parameter lists of stds (0 if fixed)
        shared     component list of parameter list of 'flag'=='=' 
    
    ready for print_components in summary,
    works for:: 

        A1 and calib
        A20, B1, B20 and their calib, 
            iterated inside ``mufit.dofit_``
    
    Used by mufit
    """

    from mujpy.tools.tools import translate
    from numpy import where
    # 
    # initialize
    #
    model_guess = dashboard['model_guess']
    ntot = sum([len(model_guess[k]['pardicts']) for k in range(len(model_guess))])
    values_in = lastfit.values
    errors_in = where(lastfit.fixed, 0.0, lastfit.errors)
    # total number of internal parameters >= number of Minuit parameters
    
    names, values_out, p, errors_out, e, shared = [], [], [], [], [], []
    nint = -1 # initialize
    nmin = -1
    lmin = []
    flag = [pardict['flag'] for component in model_guess for pardict in component['pardicts']]
    for k,component in enumerate(model_guess):  # scan the model
        component_name = component['name']
        name, value, error, share = [], [], [], []
        label = model_guess[k]['label']
        
        for j,pardict in enumerate(model_guess[k]['pardicts']): # list of dictionaries, par is a dictionary
            nint += 1  # internal parameter incremented always
            if j==0:
                name.append('{}{}_{}'.format(component_name,pardict['name'],label))
            else:
                name.append('{}_{}'.format(pardict['name'],label))
            if flag[nint] != '=': #  skip functions, they are not new minuit parameter
                nmin += 1
                lmin.append(nmin)
                p.append(values_in[nmin]) # needed also by functions
                value.append(values_in[nmin])
                # print('diretto p_in[{}] = {} -> {}'.format(nmin,p[-1],value[-1]))
                e.append(errors_in[nmin])
                error.append(errors_in[nmin]) # parvalue item is a string
                share.append(False)
            else: # functions, calculate as such
                # nint must be translated into nmin 
                string = translate(lmin,pardict['function'])  
                p.append(eval(string))
                value.append(eval(string))
                # print('{} shared p_in = {} -> {}'.format(string,p[-1],value[-1]))
                e.append(eval(string.replace('p','e')))
                error.append(eval(string.replace('p','e'))) # this is where e is used
                share.append(True)
                lmin.append(ntot) # an illegal index, was working with lmin.append(0)
        names.append(name)
        values_out.append(value)
        errors_out.append(error)
        shared.append(share)
    return names, values_out, errors_out, shared # list of parameter values 
 
def min2int_global(dashboard,p,e,krun,kgroup,nruns,ngroups):
    """
    names, values, stds, nonhash list of parameter lists for summary_global print_components

    input::

        dashboard,      dict structure
        p,              Minuit.values
        e,              Minuit.errors
        krun,           index of run in suite._the_runs_
        kgroup,         index of group in suite.grouping
        nruns,          slice dimensions[0] 
        ngroups,        slice dimensions[1]

    model_guess parameter output:: 

        names,      component list of parameter lists of names
        values_out, component list of parameter lists of their values 
        errors_out, component list of parameter lists of their stds
        nonhash,    component list of parameter list True if 'flag'!='#'

    ready for print_components in summary_global,
    iterated in ``mufit.dofit_`` for A21 B21 C1 C2 & calib

    Used by mufit
    """

    from mujpy.tools.tools import function_multi_in_components, error_propagation, get_indices
    from numpy import cos, sin, tan, sinh, cosh, tanh, log, pi, exp, sqrt, real, abs, arctan

    globpardicts = dashboard['globpardicts_guess'] # values are taken from p,e, anyway
    model = dashboard['model_guess']
    pardicts = [pardict for component in model for pardict in component['pardicts']]
    mask_function_multi = ['function_multi' in pardict.keys() for component in model for pardict in component['pardicts']]
    mask_hash =  [pardict['flag'] == '#' for pardict in globpardicts]  # works also for A21, B21, no hashes, masl_hash = []
    lmin = list(range(len(globpardicts))) # initialized to [0,1,2,3 ...]#)
    hash_indices = [k for k,m in enumerate(mask_hash) if m]
    new_hash_indices = [k for k,m in enumerate(mask_hash) if m] 
    if mask_hash:
        for k in range(len(hash_indices),len(p)):
            new_hash_indices.append(k) # builds indices of run specific Minuit parameters
    #print('tools min2int_global new_hash_ind {}'.format(new_hash_indices))
    names, values_out, stds_out, nonhash = [],[],[],[]
    khash = len(globpardicts)
    #print('tools min2int_global nruns ngroups krun kgroup {} {} {} {}'.format(nruns,ngroups,krun,kgroup))
    for kr in range(nruns):
        store = hash_indices if kr==0 else []
        for kg in  range(ngroups):
            for component in model:  # scan model components  
                component_name = component['name']
                label = component['label']
                namep, valp, stdp, nonhp = [],[],[],[]
                for j,pardict in enumerate(component['pardicts']): 
                    if j==0: # first parameter of this component
                        namep.append('{}: {}_{}'.format(component_name,pardict['name'],label))
                    else:
                        namep.append('{}_{}'.format(pardict['name'],label))
                    string = pardict["function_multi"][kgroup] if 'function_multi' in pardict.keys() else pardict["function"]
                    ind_strings = get_indices(string) # string is 'p[k_internal]'
                    ind = [int(k) for k in ind_strings] # substitute the function/function_multi indices for hash parameters 
                    for k in ind: 
                        if k in hash_indices: # a hash parameter
                            if not k in store:
                                #print('tools min2int_global lmin k khash {} {} {}'.format(lmin,k,khash))
                                lmin[k] = new_hash_indices[khash] # update lmin for this translation
                                store.append(k)
                                khash += 1
                    ishash = True if any([k in hash_indices for k in ind]) else False
                    string = translate(lmin,string) if ishash else string
                    if kr==krun and kg==kgroup:
                        if not ishash:
                            nonhp.append(True) 
                        else:
                            nonhp.append(False)# does not appènd to the ur hash parameter (krun=0)
                        key = set_key(string)
                        val = key(p)
                        err = eval(error_propagation(string))
                        valp.append(val) #csv_format.format(val)) # formatted value
                        stdp.append(err) #csv_format.format(err)) # formatted error
                if kr==krun and kg==kgroup:
                    #print('tools min2int_global kr = {}, kg = {}'.format(kr,kg))
                    names.append(namep)
                    values_out.append(valp) # all groups in the same run list
                    stds_out.append(stdp) # formats the error
                    nonhash.append(nonhp)
                # always a component list of parameter lists, list_depth = 2

    return names, values_out, stds_out, nonhash

def min2int_names(dashboard):
    """
    like min2int, produces only names

    input:: 

        dashboard, dict structure

    output:: 

        names,  component list of parameter lists, for csv
                    name of parameter[0] contains component name, 
                    all names end with '_'+label, 
                    eg mgA_0, B_0, φ_0, σ_0

    Used by mufit.prepare_csv_row and prepare_usercsv_row
    """

    model_guess = dashboard['model_guess']
    names = []
    nint = -1 # initialize
    nmin = -1
    for k,component in enumerate(model_guess):  # scan the model
        component_name = component['name']
        name = []
        label = model_guess[k]['label']
        for j,pardict in enumerate(model_guess[k]['pardicts']): # list of dictionaries, par is a dictionary
            nint += 1  # internal parameter incremented always
            if j==0:
                name.append('{}{}_{}'.format(component_name,pardict['name'],label))
            else:
                name.append('{}_{}'.format(pardict['name'],label))
        names.append(name)
    return names # list of lists of parameter names

def chunk(seq,size):
    """
    to extracts n items at a time from list a, as in e.g.   for v in chuck(a,n):  

    Used in mufit
    """

    return (seq[pos:pos + size] for pos in range(0, len(seq), size))

def list_depth(L):
    """
    returns max depth of a list of ... lists

    Used in mufit and mucomponents
    """

    if isinstance(L, list):
        return 1 + max(list_depth(item) for item in L)
    else:
        return 0 
            
def print_components(names,values,errors,shared,global_fit=False):
    """
    for all parameters of a component, returns space-separated '{} = {}({})'.format(name,value,std)]

    input, for a component at a time::

    	names,              of parameters 
    	values,             same
        stds,               same	
        shared/nohash       boolean

    ``**kwargs`` = default::

        global_fit          boolean
                'flag' == '='     not global_fit
                'flag' != '#'     global_fit  

    output::

        string to print

    "bl.A_fast 0.123(4) bl.λ_fast 12.3(4)S bl.σ_fast 0(0)"
    
    adds 'G' (global_fit) or 'S' to error of global or shared parameters
    
    Used in mufit
    """

    from mujpy.tools.tools import value_error
    ch = '' if global_fit else 's'
    val_err = [value_error(values[k],errors[k])+ch if shared[k] else value_error(values[k],errors[k]) for k in range(len(shared))]
    out = [' '.join([names[k],'=',val_err[k]]) for k in range(len(names))]
    maxlen = len(max(out,key=len))
    return " ".join([out[k]+(maxlen-len(out[k]))*' ' for k in range(len(out))])

def print_csv_components(values,errors):
    """
    returns a string spanning parameters of all components, as csv formatted value, std pairs 

    input:: 
 
        values,     list of values of component parameters for all components
        errors,     same for std

    output::

        string to print, 
            e.g. in print_components example
                "0.123,0.004,12.3,0.4,0,0,"
            notice! ends with ","

    Used in mufit
    """

    from mujpy.tools.tools import value_error_csv
    return ''.join(value_error_csv(values[k],errors[k]) for k in range(len(values)))

def mixer(t, y, f0, e=None):
    """
    y transformed to rotating frame at frequency f0 [MHz]

    mixer of y(t) with a reference cos(2*pi*f0*t)

    input::

        t,      time
        y,      signal
        f0,     frequency of cosine reference

    output::

        y_rrf = 2*y*cos(2*pi*f0*t), low-passband filtered
        
    Used in mufitplot, mix, zero-pad, filter and return an array shaped like y.
    """
    
    from numpy import asarray, cos, pi, fft, sqrt, abs as nabs
    from mujpy.tools.tools import fft_filter

    y = asarray(y)
    if e is not None: e = asarray(e)
    t = asarray(t).reshape(-1)
    n = y.shape[-1]

    if t.size != n:
        raise ValueError(f"t, shape {t.shape} must be equal to y.shape[-1], {n}")

    nfft = 2 * n
    mixed = 2 * y * cos(2 * pi * f0 * t)
    spectrum = fft.rfft(mixed, n=nfft, axis=-1)
    if e is not None:
        e2mixed = 2 * e**2 * cos(2 * pi * f0 * t)
        emixed = 2 * e * cos(2 * pi * f0 * t)
        e2spectrum = fft.rfft(e2mixed, n=nfft, axis=-1)
        espectrum = fft.rfft(emixed, n=nfft, axis=-1)

    else:
        e2spectrum = None
        espectrum = None
    filtered, efiltered, f_cut = fft_filter(t, spectrum, f0, e=e2spectrum)
    return (fft.irfft(filtered, n=nfft, axis=-1)[..., :n],
                    sqrt(nabs(fft.irfft(efiltered, n=nfft, axis=-1)[..., :n])) if e is not None else None,
                    f_cut
            )
  
def fft_filter(t, fy, f0, e= None):
    """
    returns fy, filtered above 0.2*fp, peak freq 
        
        input::

            t   time, 1d
            fy  any dimensional fft, 
                    fy.shape[-1] == t.shape
            e   error on fy, in case, using the same filter
    
    Assumes an even FFT length, as provided by mixer.
    
    Used in tools.mixer, find a global peak up to f0; retain bins up to twice its index.
    """

    from numpy import asarray, arange, where, inf, abs as nabs
    from scipy.special import erf

    #t = asarray(t).reshape(-1)
    fy = asarray(fy)
    if e is not None: e = asarray(e)
    dt = t[1] - t[0]

    m = fy.shape[-1]
    f = arange(m)             # Always 1D.
    fmax = 1 / (2 * dt)
    cutoff = (f0 * 2 / fmax) * (m - 1)
    search_mask = f <= cutoff

    # Exclude frequencies outside the search band from peak selection.
    amplitude = where(search_mask, nabs(fy), -inf)
    npeak = where(amplitude == amplitude.max())[-1].min()
    f_cut = 2*f[npeak]
    fltr = 0.5*(1-erf((f - f_cut)/(0.1*f_cut))) # erf filter # (f <= 1.2 * npeak)
    #fltr = fltr * 0.5*(1+erf((f - 0.67*cutoff)/(0.04*cutoff)))

    return fy * fltr, e * fltr if e is not None else None, f_cut

def function_multi_in_components(dashboard):
    """
    list of True/False for model_guess components pardicts if they contain the 'function_multi' key

    input:: 

        full dashboard
    
    output:: 
        mask        list, len is sum of number of parameters in components of "model_guess"
                        True where parameter pardict contains "function_multi" key
                        False otherwise

    Used in mufitplot, tools.min2int_global, tools.int2_global_method_key
    """

    return ['function_multi' in pardict.keys() for component in dashboard["model_guess"]  for pardict in component["pardicts"]]                                
def stringify_group(group):
    """
    returns a unique string for a group

    Used in tools.stringify_groups, mufit
    """

    fgroup, bgroup = group['forward'],group['backward']
    return fgroup.replace(',','_')+'-'+bgroup.replace(',','_')

def stringify_groups(groups,joinch='_'):
    """
    returns a unique string for many groups

    Used in mufit
    """

    from mujpy.tools.tools import stringify_group
    strgrp = []
    for group in groups: 
        strgrp.append(stringify_group(group))
    return joinch.join(strgrp)

def append_log(file_log, record, nrun, fgroup, bgroup, wa='a'):
    """Replace matching run/group records, or append a new record to log file"""
    from pathlib import Path

    separator = ' ' + 85 * '_' + '\n'
    path = Path(file_log)

    if wa == 'a' and path.exists():
        old_text = path.read_text(encoding='utf-8')
    else:
        old_text = ''

    blocks = old_text.split(separator)[1:]
    new_block = record[len(separator):]

    run_tag = f'| Run {nrun}:'
    group_tag = f'group: {fgroup} - {bgroup}      offs ='

    updated = []
    replaced = False

    for block in blocks:
        header = block.split('\n', 1)[0]
        matches = header.startswith(run_tag) and group_tag in header

        if matches:
            if not replaced:
                updated.append(new_block)
                replaced = True
            # Discard any further duplicates of this run/group.
        else:
            updated.append(block)

    if not replaced:
        updated.append(new_block)

    path.write_text(
        separator + separator.join(updated),
        encoding='utf-8',
    )

def append_global_log(file_log, record, nrun):
    """Replace a complete run record, removing duplicates, or append it to a global log."""
    from pathlib import Path

    separator = ' ' + 96 * '_' + '\n'
    path = Path(file_log)

    old_text = path.read_text(encoding='utf-8') if path.exists() else ''
    blocks = old_text.split(separator)[1:]
    new_block = record[len(separator):]
    run_tag = f'| Run {nrun}:'

    updated = []
    replaced = False

    for block in blocks:
        header = block.split('\n', 1)[0]

        if header.startswith(run_tag):
            if not replaced:
                updated.append(new_block)
                replaced = True
        else:
            updated.append(block)

    if not replaced:
        updated.append(new_block)

    path.write_text(
        separator + separator.join(updated),
        encoding='utf-8',
    )

def rshp(y):
    """Convert suite arrays to plot shape, combining runs and groups.

    output::

        y    reshaped and squeezed
                    (remove singleton dimensions) 

        suite array are 3d 2d or 1d
        plot must be 1d, for static plot
                 2d, for anim
    
    Used in mufitplot, mucomponents
    """

    if y.ndim == 3:
        y = y.reshape(-1, y.shape[-1])
    return y.squeeze()

# DOCGROUP: generic tools

def format_floats(data, fmt=".2f"):
    if isinstance(data, list):
        return [format_floats(item, fmt) for item in data]
    return f"{data:{fmt}}" 

def format_np(data):
    from numpy import array2string
    return array2string(data, formatter={"float_kind": lambda x: f"{x:.2f}"})

# DOCGROUP: mucomponents tools

def set_alpha(pars,slice_nrun,slice_ngroup): # (alphas,_slice_nruns_,_slice_ngroups_,nruns,ngroups)
    """
    returns array of alpha values for mufit (Minuit pars, or suite.groups[:]['alpha'], depending on calib)

    input:: 

        pars,           alpha or whole Minuit parameters, 
                        if len(pars) > ngroup: # calib fit
                            Minuit pars in alxxyy multi-run, -group, -both fit
                            (al is global)
                        else: # non-calib fit
                            suite.groups[:]['alpha']
        slice_nrun,     number of runs in slice
        slice_ngroup,   number of groups in slice

    output::

       _alpha,           where _alpha.shape[0] == mumodel._asymmetry_.shape[0]

    Used in mumodel, so that alpha * yb preserves yf, yb shapes
    """

## SYNOPSIS: the conditionals works for both mufit and mufitplot
#
#   works for both first ngroup al minuit parameters, and ngroup suite.groups[:]['alpha'] 
#
##      (slice_nruns, slice_ngroups)
## A1    (1,1)   _alpha_plot is == A1*  same 1d
## A20   (1,ngroups)            == A21 mufit is 1d, ngroups > _slice_ngroups -> mufitplot is 2d group
## A21   (1,ngroups)            == A21* same 2d group
## B1    (nruns,1)              == A1  mufit ia 1d, nruns > _slice_nruns -> mufitplot is 2d run 
## B20   (nruns,ngroups)        == B21 mufit is 2d run, nruns > slice ,ngroups > slice -> mufitplot is 3d
## B21   (nruns,ngroups)        == B21* same 3d
## C1    (nruns,1)              == C1*  same 2d run
## C2    (nruns,ngroups)        == C2*  same 3d
# possible to use it also in mufiplot? 
#   alpha is either a list of group alphas (for non calib) or the lastfits list of lists of parameter values (for calib)
# original works for mufit based on slice_nrun, slice_ngroup

    from numpy import array 

    if (slice_nrun,slice_ngroup) == (1,1): # 1d - mufit: A1,A20,B1,B20, slices (1,1); mufitplot: A1, single al slice (1,1)
        return array([pars[0]]) # always a 1d asymmetry

    elif slice_nrun == 1: # 2d group - mufit: A21, B21 slices = (1,ngroup),(1,n); mufiplot: A21, A20, slices is (1,n),(1,1) same al
        return array([[pars[k]] for k in range(slice_ngroup)]) # always a 2d asymmetry with ngroup alphas
    
    elif slice_ngroup == 1: # 2d run - mufit: C1 slices is (n,1); mufitplot: C1, B1 slices ia (n,1), (1,1)
        return array([
            [pars[0]] for k in range(slice_nrun)
            ]) # in C1 nrun>1 but al is global, in B1 (local) nrun == 1, in both cases they do not depend on k
    
    else: # 3d - mufit: C2; mufitplot: C2, B21, B20
        alpha = array([
            [ [pars[k]] for k in range(slice_ngroup)
            ] for kr in range(slice_nrun)
            ]) # in C2 al are global, local in B20, B21, in both cases they do not depend on kr
        return alpha 

def set_alpha_plot(pars,nrun,ngroup,glob=False): # (alphas,_slice_nruns_,_slice_ngroups_,nruns,ngroups)
    """
    returns array of alpha values for mufitplot (Minuit pars, or suite.groups[:]['alpha'], depending on calib)

    input:: 

        pars,           if calib 
                            lastfits list of lists of parameters 
                            from alxxyy multi-run, -group, -both fit
                        else # non-calib fit
                            reproduce the same from suite.groups[:]['alpha']
                            [[alpha[k]] for j in range(nr) for k in range(ng)] A1, B1, A20, B20
                            [[alpha[k] for k in range[ng]]] A21, C1, C2
                            [[alpha[k] for k in range[ng]] for j in range(nr)] B21 
        nrun,           number of runs in suite
        ngroup,         number of groups in suite
        glob            False (A1, A20, B1, B20) 
                        True (A21, B21, C1, C2) 

    output::

       _alpha,           where _alpha.shape[0] == mumodel._asymmetry_.shape[0]

    Used in mumodel, so that alpha * yb preserves yf, yb shapes
    """

## SYNOPSIS: the conditionals works for both mufit and mufitplot
#
#   works for both first ngroup al minuit parameters, and ngroup suite.groups[:]['alpha'] 
#
##      (slice_nruns, slice_ngroups)
## A1    (1,1)   _alpha_plot is == A1*  same 1d
## A20   (1,ngroups)            == A21 mufit is 1d, ngroups > _slice_ngroups -> mufitplot is 2d group
## A21   (1,ngroups)            == A21* same 2d group
## B1    (nruns,1)              == A1  mufit ia 1d, nruns > _slice_nruns -> mufitplot is 2d run 
## B20   (nruns,ngroups)        == B21 mufit is 2d run, nruns > slice ,ngroups > slice -> mufitplot is 3d
## B21   (nruns,ngroups)        == B21* same 3d
## C1    (nruns,1)              == C1*  same 2d run
## C2    (nruns,ngroups)        == C2*  same 3d
# now for calib A1, ... ,C2  shape must be
# A1 a scalar, p[0,0], otherwise the array of the following lists: (nr,ng)==(1,1) non global len(pars)==1
# A20, B1, B20 [[p[0]] for p in pars] ng, nr, nr*ng fits, shape (ng,1), (nr,1), (nr,ng)  (nr,ng) == (1,ng) or (nr,1) or (nr,ng) len(pars)>1
# B21 [[p[k]] for p in pars for k in range(ng)] nr fits, shape (nr*ng,1) (nr,ng) len(pars)>1
# A21, C1, C2 [[pars[0,k]] for j in range(nr) for k in range(ng)] 1 fit -> only lastfits[0], shape (nr*ng,1), (1,ng),(nr,1),(nr,ng) global len(pars)==1
# now for non calib, call a = [[suite.groups[k]['alpha']] for k in range(ng)] (notice extra []) shape must be
# A1 alphas[0.0], scalar OK len(alphas) == 1
# A20 [[a] for a in alphas] ng fits, shape (ng,1) len(alphas)>1
# A21 [[a] for a in alphas] single fit, shape (ng,1) len(alphas)>1
# B1 [[alphas[0]] for k in range(nr)] nr fits, shape (nr,1) len(alphas)==1
# C1 [[alphas[0]] for k in range(nr)] single fit, shape (nr,1) len(alphas)==1
# B20 [[a] for k in range(nr) for a in alphas] nr*ng fits, shape (nr*ng,1) len(alphas)>1
# B21 [[a] for k in range(nr) for a in alphas] nr fits, shape (nr*ng,1) len(alphas)>1
# C2 [[a] for k in range(nr) for a in alphas] 1 fit, shape (nr*ng,1) len(alphas)>1
# works if caller reproduces minimal pars:
# A1, B1, A20, B20 [[alpha[k]] for j in range(nr) for k in range(ng)]
# A21, C1, C2 [[alpha[k] for k in range[ng]]] 
# B21 [[alpha[k] for k in range[ng]] for j in range(nr)]
    from numpy import array

    if glob:
        if len(pars)>1: # B21
            return array([[p[k]] for p in pars for k in range(ngroup)])
        else: # A21, C1, C2
            return array([[pars[0][k]] for j in range(nrun) for k in range(ngroup)])
    else:
        if len(pars)>1: # A20, B1, B20
            return array([[p[0]] for p in pars])
        else: # A1
            return array(pars[0][0])

def translate(lmin,function_in):
    """
    input::

        lmin,           list, minuit index replacements, 
                            one for each mudashed index, -1 is blank
        function_in,    function string, to be translated
                            user writes mudashed indices
                            minuit needs minuit paramater indices

    output::

        function_out:   translated function
                            contains the right minuit parameter

    example::
 
       translate([0,0,1,2],'p[0]*2+p[3]') yields 'p[0]+2*p[2]'

    Used in int2_method_key and min2int
    """

    from copy import deepcopy
    from mujpy.tools.tools import findall
    # print(' nint = {}, lmin = {}\n{}'.format(nint,lmin,function_in))
    function_out = deepcopy(function_in)
    # search for integers between '[' and ']'
    start = [i+1 for i in findall('[',function_out)]  
    # finds index of number after all occurencies of '['
    stop = [i for i in findall(']',function_out)]
    # same for ']'
    nints = [function_out[i:j] for (i,j) in zip(start,stop)] 
    # this is a list of strings with the numbers to be replaced
    try: 
        nmins = [lmin[int(function_out[i:j])] for (i,j) in zip(start,stop)]
    # replacements integers
        for lstr,m in zip(nints,nmins):
            function_out = function_out.replace(lstr,str(m))    
        return function_out
    except Exception as err: # supposes that err is list index out of range
        print('Exception: {}'.format(err))
        print("If Exception is 'list index out of range' then probably")
        print("**** One or more model parameters with flag  '='")
        print("     point to other model parameters with an '=' flag")
        print("**** Check function syntax and model layout")
        return False

def value_error(value,error):
    """
    produces formatted 'v(e)' for value and its std

    input::

        value,      float
        error,      float, std of value

    output::
    
        string,     formatted v(e)
                        v has same lsd as e
                        e is one digit
    
    Used in mufit
    """

    from numpy import floor, log10, seterr
    # from ast import literal_eval as aeval
    eps = 1e-10 # minimum error
    if error>eps: # normal error
        exponent = int(floor(log10(error)))  
        most_significant = int(round(error/10**exponent))
        if most_significant>9:
            exponent += 1
            most_significant=1
        exponent = -exponent if exponent<0 else 0
        form = '{:.'
        form += '{}'.format(exponent)
        form += 'f}({})'
        string = form.format(value,most_significant)
    else:
        if abs(value)<eps:
            string = '(0(0)' # too small both
        else:
            form = '{}(0)'
            string = form.format(value) # too small error
    return string
    
def value_error_csv(value,error):
    """returns a string of the format v, e, with the correct precision


        value,      float
        error,      float, std of value

    output::
    
        string,     formatted v,e
                        v has same precision as e
                        e is one significant digit

    Used in mufit, tools.print_csv_components
    """

    from numpy import floor, log10, seterr
    # from ast import literal_eval as aeval
    eps = 1e-10 # minimum error
    if error>eps: # normal error
        exponent = int(floor(log10(error)))  
        most_significant = int(round(error/10**exponent))
        if most_significant>9:
            exponent += 1
            most_significant=1
        exponent = -exponent if exponent<0 else 0
        form = '{:.'
        form += '{}'.format(exponent)
        form += 'f},{:.'
        form += '{}'.format(exponent)
        form += 'f},'
        string = form.format(value,error)
    else:
        if abs(value)<eps:
            string = '0,0,' # too small both
        else:
            string = '{},0,'.format(value) # too small error
    return string

def version_flag(mufit_method):
    """
    generates a string with the fit types AB1, AB20, AB21, C1, C2
    
    included in the log and csv filename version 
    
    Used in mufit
    """
    if mufit_method.A1() or mufit_method.A1_calib():
        return "AB1"
    elif mufit_method.A20() or mufit_method.A20_calib():
        return "AB20"
    elif mufit_method.A21() or mufit_method.A21_calib():
        return "AB21"
    elif mufit_method.B1() or mufit_method.B1_calib():
        return "AB1"
    elif mufit_method.B20() or mufit_method.B20_calib():
        return "AB20"
    elif mufit_method.B21() or mufit_method.B21_calib():
        return "AB21"
    elif mufit_method.C1() or mufit_method.C1_calib():
        return "C1"
    elif mufit_method.C2() or mufit_method.C2_calib():
        return "C2"
    else:
        return "_"

def transliterate(string_in):
    """
    changes variables 'p[k]' in function strings to 'x,y,z', for sympy

    input::

        string_in,      function string, 
                            e.g. '(1-p[2])*p[3]' 
        
    output:: 

        string_out,     translated string
                            e.g. '(1-x)*y'
        indices,        list of unique indices (strings)
                            e.g. ['2','3']

    searches 'p[d]', substitutes 'x', 'y', 'z', 'u', 'v', 'w', in this order.
    
    Used by minuit, tools.error_propagation
    """

    import re
    symbols = ['x','y','z','u','v','w']
    indices = re.findall(r'p\[(\d+)\]',string_in)
    indices = list(dict(zip(indices,indices)))
    nind = len(indices)
    for k,x in enumerate(symbols[:nind]):
        string_in = re.sub(r'p\['+indices[k]+r'\]',x,string_in)
    return string_in, indices

def litertransate(string,indices):
    """
    reverse of translitterate, reproduces a function string

    input::  

        string      error_propagation formula in terms of 'x', 'y', 'z', ...  
                        must become same formula with 
                                    'x' -> 'p[k]', k = int(indices[0])
                                    'y' -> 'p[k]', k = int(indices[1]) ...
        indices     list of string indices in string, 
                                    substituted by 'x', 'y', etc.
        
    output::

        string,      after the substitution
                        e.g string = 'x*z**2', indices = ['0','2','5`]
                        yields string = 'p[0]*p[5]**2'

    Used by mufit, tools.error_propagation
    """

    import re
    symbols = ['x','y','z','u','v','w']
    nind = len(indices) 
    for k,x in enumerate(symbols[:nind]):
        string = re.sub(x,'p['+indices[k]+']',string)
    return string

def error_propagation(string_in):
    """
    returns a function string that can evaluate the error propagation of string_in

    input: 

        string_in,      'function' of 'function_multi', 
                            e.g. '(1-p[2])*p[3]'

    output:: 

        string_out,     evaluates error propagation, 
                            e.g. "sqrt((p[3]*e[2])**2+((1-p[2])*e[2])**2)"
    
    calculated with transliterate, sympy, litertransate
    
    Used by  mufit, tools.min2int_global
    """

    from mujpy.tools.tools import transliterate, litertransate
    from sympy import sympify, diff, symbols
    x,y,z,u,v,w = symbols('x y z u v w')
    string, indices = transliterate(string_in)
    expression = sympify(string)
    nind = len(indices)
    variables = [x,y,z,u,v,w]
    string_out = 'sqrt('
    for k,x in enumerate(variables[:nind]):
        dx = str(diff(expression,x))
        # string_out += '('+re.sub(r'p\['+indices[k]+r'\]',x,string_in)+'*e['+str(indices[k])+'])**2'
        string_out += '(('+litertransate(dx,indices)+')*e['+str(indices[k])+'])**2'
        string_out += '+'
    string_out = string_out[:-1]+')'
    return string_out

# DOCGROUP: mudashed tools

def get_gtotals(suite):
    """
    calculates the grand totals and group totals for multi run multi group 

    input::
    
        self.suite of class musuite

    returns:: 

        totalcounts (list of run total str)
        groupcounts (list of lists group total str) 
        nsbin, maxbin (str)

    used in mudashed
    """

    from numpy import array, concatenate
    # called only by self.suite after having loaded a run or a run suite

    ###################
    # grouping set 
    # suite.grouping['forward'] and suite.grouping['backward'] are np.arrays of integers
    # initialize totals
    ###################
    grc = []
    for k,grpdict in enumerate(suite.grouping):
        if not k: # k is 0
            gr = concatenate((grpdict['forward'],grpdict['backward']))
            grc.append(gr)
        else:
            g = concatenate((grpdict['forward'],grpdict['backward']))
            grc.append(g)

    ts,gs =  [],[]
    n1 = suite.offset+suite.nt0[0]
    for k,runs in enumerate(suite._the_runs_):
        tsum = 0
        ggs = []
        for j,group in enumerate(grc):
            gsum = 0
            for counter in group:
                for j,run in enumerate(runs): # add values for runs to add
                    if suite.datafile[-3:]=='bin' or suite.datafile[-3:]=='mdu' or suite.datafile[-4:]=='root':
                        n1 = suite.offset+suite.nt0[counter] 
                    histo = array(run.get_histo_vector(counter,1))[n1:].sum() 
                    gsum += histo
                    tsum += histo
            gggs = '{:.2f}'.format(gsum/1e6)+'Mev'
            ggs.append(gggs)
        gs.append(ggs)
        ts.append('{:.2f}'.format(tsum/1e6)+'Mev')
    return ts, gs, '{:.3}'.format(suite._the_runs_[0][0].get_binWidth_ns()), str(suite.histoLength)

def check_multigroup(group,alpha,numhis):
    """check Group shorthand and alpha
    
    input::
        
        group,      shorthand csv string
                        see grouping, musuite tools
        alpha,      string of a float (auto replace ',' with '.')
        numhis      number of histograms

    output:: 
        
        grp_cal,    dict, if ok
                    error message if not ok

    a subset of grouping used in mudashed
    """

    from mujpy.tools.tools import get_grouping
    try:
        forward, backward = group.split('-')
        fg, bg = get_grouping(forward), get_grouping(backward)
        if isinstance(fg,str): raise ValueError(fg)
        if isinstance(bg,str): raise ValueError(bg)
        if not fg.dtype == int or not bg.dtype == int: raise ValueError('non integer indices')
        if not all(fg)>=0 or not all(bg)>=0: raise ValueError('negative indices')
        if not all(fg)<numhis or not all(bg)<numhis: raise ValueError('indices outside histogram range')
        grp_cal = {'forward':forward, 
                  'backward':backward, 
                   'alpha':float(alpha.replace(',','.'))}
        return grp_cal 
    except ValueError as e:
        text = 'ValueError {}'.format(e)
        text += '\nGroup syntax error:\ncheck: {}, α = {}'.format(group,alpha)
        return text

def widg2pardicts(global_box,edit=False):
    """
    validates and transforms global_box widgets into dashboard["globpardicts_guess"]

    input::

        global_box      self.global_box widget container
        edit            False (default), True skips checks

    validates global::

        all pardict{'name'] are not empty
                            are unique
        no three consecutive pardict['values'] are 0
        all values are within limits (by invalid_err_lim)
    """

    from mujpy.tools.tools import invalid_err_lim, limits
    from ast import literal_eval as aeval



    pardicts = []
    #                    kid[0]             kid[1]     kidd0  kiddd0...n   Kidd1 kiddd0...m
    # global_box = VBox([HBox([hsp,gt,hsp]),HBox([VBox([HBox(leftparwidgs),HBox(rightparwidgs)])])])
    n_col_left, n_col_right = len(global_box.children[1].children[0].children),len(global_box.children[1].children[1].children)
    kmax = n_col_left+n_col_right-2 # number of parameters aka NG_int.value (n_col includes labels)

    values = []
    npar = [0, len(global_box.children[1].children[0].children)-1] # HBox for labels and pardicts 
    for k in range(2): # global_box: 0 is left column, 1 is right column
        parwidgs = global_box.children[1].children[k].children[1:]
        names = [parw.children[1].value for parw in parwidgs]
        no_name = [j for j,nam in enumerate(names) if nam=='']
        if no_name and not edit:
            return pardicts, 0, "\n".join([f"global parameter {j+npar[k]}: empty name" for j in no_name])
        v_strings = [parw.children[2].value for parw in parwidgs]
        list_float_val = [aeval(vs) if vs[0]=='[' else [aeval(vs.replace(',','.'))] 
                 for vs in v_strings]
        values.extend([v[0] for v in list_float_val])
    # check across two columns
    duplicate_name = {nam for nam in names if names.count(nam)>1}
    if duplicate_name and not edit: 
        return pardicts, 0, (f"Duplicate global parameter names: {duplicate_names}"
                            "\nChoose unique names, please")
    if any(
        a == b == c == 0
        for a, b, c in zip(values, values[1:], values[2:])
        ) and not edit: 
        return pardicts, 0, ("Set all global guess values?"
                             "\nDetected >=3 consecutive 0"
                             "\n(if it is OK, change any of them to 0.001)") 

    for k,parwidgs in enumerate(global_box.children[1].children[0].children): # left column
        pardict = {}
        if k: # skips k=0 labels
            value = parwidgs.children[2].value # string, can be '1.2' or '[1.2,3.2]'
            if value:
                values = aeval(value) if value[0]=='[' else [aeval(value.replace(',','.'))]
            elif edit:
                values = [0.0] 
            else: # parwidgs.children[2].value is an empty string
                return [], 0,  f'global parameter {k-1} empty value'
            for value in values:
                invalid = invalid_err_lim(value,
                                      parwidgs.children[4].value,
                                      limits(parwidgs.children[5].value))  
                if invalid: 
                    return [], 0, f'global parameter {k-1}: '+invalid
            pardict['name'] = parwidgs.children[1].value # string
            # need widget to be Text to allow lists, but pardict['value'] must be floats or lists of floats, 
            pardict['value'] =  values if len(values)>1 else values[0] # list of floats or float
            pardict['flag'] = parwidgs.children[3].value # string
            pardict['error'] = parwidgs.children[4].value # float
            pardict['limits'] = limits(parwidgs.children[5].value) # translates list of csv string to values
            if parwidgs.children[7].value: pardict['positive_parity'] = parwidgs.children[7].value
            pardicts.append(pardict)
    kleft = len(pardicts)
    for k,parwidgs in enumerate(global_box.children[1].children[1].children): # right column
        pardict = {}
        if k: # skips k=0 labels
            value = parwidgs.children[2].value # string, can be '1.2' or '[1.2,3.2]'
            if value:
                values = aeval(value) if value[0]=='[' else [float(value)]
            else:
                values = [0]
            for value in values:
                invalid = invalid_err_lim(value,
                                      parwidgs.children[4].value,
                                      limits(parwidgs.children[5].value))  
                if invalid and not edit: 
                    return [],0, f'\nglobal parameter {kleft+k-1}:'+invalid
            pardict['name'] = parwidgs.children[1].value # string
            #value = parwidgs.children[2].value
            #if value:
            #    values = eval(value) if value[0]=='[' else [float(value)]
            #else:
            #    values = [0]
            pardict['value'] =  values if len(values)>1 else values[0] # float
            # for sequentila fits may be a list, i.e. a string as w2idgets value
            pardict['flag'] = parwidgs.children[3].value # string
            pardict['error'] = parwidgs.children[4].value # float
            pardict['limits'] = limits(parwidgs.children[5].value) # translates list of csv string to values
            if parwidgs.children[7].value: pardict['positive_parity'] = parwidgs.children[7].value
            pardicts.append(pardict)
    return pardicts, kmax, ''

def limits(string):
    """
    translates string 'x,y' to list of two corresponding of type floats and None 

    used by mudashed.dump_dashed
    """
    nones = string.count('None')
    return  [None, None] if nones == 2 else [None, float(string.split(',')[1])] if nones == 1 and string.index('None')== 0 else [float(string.split(',')[0]),None] if nones ==1 else [float(s) for s in string.split(',')]

def check_dashboard_json(dashboard):
    """
    checks for typos against list of allowed keys

    returns error message if not OK, or '' if OK.
    Used in mudashed._on_LL, mudashed._on_LF 
    """

    allowed_keys = ["version",
                    "fit_range",
                    "offset",
                    "globpardicts_guess",
                    "model_guess",
                    "globpardicts_result",
                    "model_result",
                    "name",
                    "value",
                    "flag",
                    "error",
                    "limits",
                    "positive_parity",
                    "label",
                    "pardicts",
                    "function",
                    "function_multi",
                    "std",
                    "chi2",
                    "grp_calib"
                    ]
    #print(len(allowed_keys))
    for key in dashboard.keys():
        allowed = [allowed_keys[i] for i in [0,1,2,3,4,5,6,18,19]]
        if key not in allowed: return 'dashboard key {} not allowed'.format(key)
    if allowed_keys[3] in dashboard.keys(): # globpardicts
        allowed = [allowed_keys[i] for i in range(7,13)]
        for pardict in dashboard[allowed_keys[3]]:
            for key in pardict: 
                if key not in allowed: return 'globpardicts_guess keys'
    for kc,component in enumerate(dashboard[allowed_keys[4]]):
        allowed = [allowed_keys[i] for i in [7,13,14]]
        for key in component:
            if key not in allowed: return 'model keys'
        allowed = [allowed_keys[i] for i in [7,8,9,10,11,15,16]]
        for kp,pardict in enumerate(component["pardicts"]):
            for key in pardict:
                if key not in allowed: return '{}{} pardict {} keys'.format(component['name'],kc,kp)
    return ''
 
def pardicts2widgets(pardicts,flags,NG,observe):
    """
    unwraps pardicts list of dicts into global_box boxes of widgets

    input:: 
        
        pardicts is globpardicts_guess
        flags is allowed flag values
        NG is number of global parameters
        observe     the prototype callback method (mudashed._on_add_del_plot) 

    output::

        self.global_box.children        widgets
        self._pardicts_observers        list of callbacks
                                            each is a partial of the prototype
                                            with kp, pardict index, preset as first arg 


    """

    from mujpy.tools.tools import glob2widgets
    from ipywidgets.widgets import Text, HBox, HTML, Label, Layout, VBox
    from functools import partial as addkwarg

    hspacer = Label(' ',layout={'width':'42%','height':'16pt'})
    glotitle = Text(value='global parameters',disabled=True,layout={'width':'14%','height':'16pt'})
    gbt_style = "<style>.gbt_input input { background-color:#FFDAB9 !important; }</style>"
    glotitle.add_class('gbt_input')
    global_title = HBox([hspacer,HTML(gbt_style),glotitle,hspacer])
    keys = ['p[k]','name','value','flag','error','limits','add/del','par>0']
    keylen = ['5%','10%','20.5%','9%','16%','17%','11%','8%']
    labels = [Label(value=key,layout=Layout(width=klen)) for key,klen in zip(keys,keylen)]
    n_columns = NG//2+NG%2
    
    # now add one row of widgets per pardict
    left_column, right_column = [HBox(labels)],[HBox(labels)] # first row of labels
    pardicts_observers = []
    for kp,pardict in enumerate(pardicts[:n_columns]):
        callback = addkwarg(observe,kp)
        pardicts_observers.append(callback)
        if 'positive_parity' not in pardict: pardict['positive_parity']=False
        left_column.append(glob2widgets(kp,pardict,flags,keylen,callback))
    for kp,pardict in enumerate(pardicts[n_columns:]):
        callback = addkwarg(observe,kp+n_columns)
        pardicts_observers.append(callback)
        if 'positive_parity' not in pardict: pardict['positive_parity']=False
        right_column.append(glob2widgets(kp+n_columns,pardict,flags,keylen,callback))
    return [global_title,HBox([VBox(left_column),VBox(right_column)])], pardicts_observers   

def glob2widgets(kp,pardict,flags,keylen,callback):
    """
    unwraps pardict into widgets

    input::
        
        kp,         internal dashbord parameter index
        pardict,    dashboard dict for this parameter
        flags,      allowed flag symbols
        keylen,     widgets widths
        observe,    callback function for the 'plot' Dropbox, drop
    
    order is 'p[k]' 'name' 'value' 'flag' 'error' 'limits' ' +-plt' 'par>0'.
    Used in mudashed
    """

    from ipywidgets.widgets import HBox, Label, Combobox, FloatText, Dropdown, Text, Checkbox, Layout
    
    drop = Dropdown(value='+-',options = ['+-','add','del'],tooltip='del,add\nor subplot\npar {}'.format(kp),layout=Layout(width=keylen[6]))
    drop.observe(callback,names='value')
    combobox = Combobox(options=['α','λ','σ','φ','Δ','β','θ','δ','ν','τ'], #placeholder='ty+sel',
             value=pardict['name'],layout=Layout(width=keylen[1]))
    combobox.add_class("no-combo-arrow")
    return HBox([
    Label(value=str(kp),layout=Layout(width=keylen[0])), 
    combobox, 
    Text(value=str(pardict['value']),layout=Layout(width=keylen[2])), 
    Dropdown(options = flags,value=pardict['flag'],layout=Layout(width=keylen[3])), 
    FloatText(value=pardict['error'],layout=Layout(width=keylen[4])),
    Text(value=tup2str(pardict['limits']),tooltip='e.g. 0,1\nor 0,None\nor None,None',layout=Layout(width=keylen[5])),
    drop,
    Checkbox(value=pardict['positive_parity'],tooltip='2nd migrad'+'\nunbound p['+str(kp)+']',indent=False,layout=Layout(width=keylen[7]))
    ])

def comp2widgets(component,k):
    '''
    returns mudashed HBox of widgets for input component (dict), k (index)
    
    produces::

        Text str(k):name, disabled = True
        Label tag
        Text tag [default str(k)]
        Checkbox FFT value = True 
        Label FFT 
    
    Used in mudashed
    '''

    from ipywidgets.widgets import HBox, Text, Label, Checkbox, Layout, HTML, VBox
    ruler = HTML(
    value="""
    <div style="width:100%; background: #eee; border: 0px solid #ccc; position: relative; height: 3px;">
    </div>
    """
    )   
    #<div style="position: absolute; left: 0%; border-left: 2px solid black; height: 100%;"></div>
    #<div style="position: absolute; left: 25%; border-left: 1px solid gray; height: 50%;">25</div>
    #<div style="position: absolute; left: 50%; border-left: 2px solid black; height: 100%;">50</div>
    #<div style="position: absolute; left: 75%; border-left: 1px solid gray; height: 50%;">75</div>
    #<div style="position: absolute; left: 100%; border-left: 2px solid black; height: 100%; transform: translateX(-100%);">100</div>
    width = ['15%','8%','5%','12%','7%','4%'] # total 36%

    is_alpha = component['name'].strip().lower() == 'al'

    fft_check = Checkbox(
        value=not is_alpha,
        disabled=is_alpha,
        tooltip='subtract\n(residues FFT)',
        indent=False,
        layout=Layout(width=width[5]),
    )
    if is_alpha:
        def keep_alpha_fft_off(change):
            if fft_check.value:
                fft_check.value = False
            if not fft_check.disabled:
                fft_check.disabled = True

        fft_check.observe(
            keep_alpha_fft_off,
            names=['value', 'disabled'],
        )

    widgets = [Label(value='component:',layout=Layout(width=width[0])),
               Text(value=component['name'],disabled=True,layout=Layout(width=width[1])),
               Label(value='tag',layout=Layout(width=width[2])),
               Text(value=str(k),tooltip='par name tag',layout=Layout(width=width[3])),
               Label(value='FFT',layout=Layout(width=width[4])),
               fft_check]
    component_box =  VBox([ruler,HBox(widgets)])# if k else  VBox([HBox(widgets)])
    return component_box  

def par2labels(pardict):
    '''
    returns mudashed HBox of Labels for model box parameters

    see par2widgets.
    Used in mudashed
    '''

    from ipywidgets.widgets import HBox, Label,  Layout
    width = ['5%','8%','25%','20%','30%'] # total 88%
    widgets = [Label(value='p[k]',layout=Layout(width=width[0])),
               Label(value='Name',layout=Layout(width=width[1])),
               Label(value='Value',layout=Layout(width=width[2])),
               Label(value='Flag',layout=Layout(width=width[3])),
               Label(value='Function',layout=Layout(width=width[4]))]
    return HBox(widgets)

def par2widgets(pardict,k,glob=False,NG = 0):
    '''
    returns mudashed HBox of widgets for model box

    input::
        
        pardict,    parameter in model box
        k,          index of parameter

    ``**kwargs`` = default::

        glob = False    True counts also global parameters
        NG = 0          number of global parameters 

    output widgets::

        Label str(k)
        Text name disabled = True
        Text value
        Dropdown Flag 
        Text Function
    
    Used in mudashed
    '''

    from ipywidgets.widgets import HBox, Text, FloatText, Label, Dropdown, Layout
    width = ['5%','8%','25%','20%','30%'] # total 88%
    options = ['=','!'] if glob else ['~','!','=']
    value = 0 if 'value' not in pardict else pardict['value']
    if 'function_multi' in pardict:
        function = ';'.join(pardict['function_multi'])
    elif 'function' in pardict:
        function = pardict['function']
    else:
        function = ''

    if glob:
        dropdescript  = '--->'
        flag = '='
        labval = ' '
        placeholder = 'vars: p[0] ... p['+str(NG)+']'
    else:
        dropdescript  = '<---'
        flag = pardict['flag'] if 'flag' in pardict else '~'
        labval = str(k)
        placeholder = 'vars: p[0] ... p['+str(k-1)+']' if k else 'do not use'
    drop = Dropdown(description= dropdescript ,tooltip='~ free\n! fix,\n= Function',layout=Layout(width=width[3]),style={'description_width': '40%'},)
    #drop.value = None
    drop.options = options
    drop.value = flag
    widgets = [Label(value=labval,layout=Layout(width=width[0])),
               Text(value=pardict['name'],disabled=True,layout=Layout(width=width[1])),
               FloatText(value=value,tooltip='a float',layout=Layout(width=width[2])),
               drop,
               Text(value=function,placeholder=placeholder,tiptool='select Flag =\ntype chosen f(vars)',layout=Layout(width=width[4]))]
    return HBox(widgets)

def read_pardict_from_widgets(kids,kmax,glob):
    """
    reads model widgets from kids, returns name, value, flag, function (or ValueError)

    input::

        kids,       HBox.children of widgets 
                        accesses .value at index 1,2,3,4 (see par2widgets)
                        global fits ignore value (nothing ad hoc here)
                        muvalid checks math syntax
                        value checks done by add_step_limits
        kmax,       verify 0 < indices < kmax 
                        (number of globals or present internal index k)  
            
        glob        True is fit is global
                        (check that all flags are '=')
    
    output::
        
        pardict,    single model parameter dict
                        keys: "name", "value", "flag", "function" or "function_multi"
                            "function" is a string, ".._multi"  is a list of strings 
                        (errors, limits, pospar dealt by adds_step_limits)
                    pardict is error message if:
                        non "=" flag if global
                        error in algebra
                        reference to parameter index out of limits
                 
    Used by mudashed.build_dashed
    """
    from mujpy.tools.tools import muvalid
    import re

    na, va, fl, fum = [widg.value for widg in kids.children[1:]]
# [skip k] name value flag function or function_multi
    fu = re.split("[;,]",fum)

    if glob:
        not_assigned = [k for k, flag in enumerate(fl) if flag != '=']
        if not_assigned: return f'Flags must be "=" in global model\n{na[not_assigned[0]]} is not' 
    for f in fu: 
    # check function syntax
        invalid = False
        if f: invalid = muvalid(f) # avoid check on empty function
        if invalid: # fail returns error message (True), success returns '' (False)
            return invalid # returns the error message, a string
        # checks "p[k]" index respects bounds (global and sequential fits)
        invalid = not all([int(k)<kmax and int(k)>=0 for k in get_indices(f)])
        if invalid:
            for k in get_indices(f):
                kk = -1
                if not (int(k)<kmax and int(k)>=0): 
                    kk = k # find which is out of bounds
                    break
            return f'index {kk} out of bounds' # informative error message
    #if not glob: # check invalid 
    #pardict = {'name':na,'flag':fl}
    pardict = {'name':na,'value':va,'flag':fl}
    if len(fu)==1:
        pardict['function']=fu[0]
        pardict.pop('function_multi',None)
    else:
        pardict['function_multi'] = fu 
        pardict.pop('function',None)
    return pardict # returns a dict

def tup2str(tup):
    """
    translates a tuple of floats to a csv string (for ipwidgets Text)

    (float includes None) 
    Used in tools.glob2widgets
    """
    return ','.join(str(tup[i]) for i in range(len(tup)))

def invalid_err_lim(value,error,limits):
    """
    returns a specific ValueError if parameters are inconsistent
    
    Used in mudashed
    """
    if value !=0 and error > abs(value): 
        invalid = 'abs(value)<=error' 
    elif limits[0] and value < limits[0]:
        invalid = 'value < limits[0]'
    elif limits[1] and value > limits[1]:
        invalid = 'value > limits[1]'
    else:
        invalid = '' # False, i.e valid

def validmodel(model):
    """
    checks validity of model name, e.g. "almlmg"
    
    Used in mudashed
    """

    from mujpy.tools.tools import _available_components_
    # print('validmodel: {}'.format(model))
    available_components =_available_components_() # creates list automagically from mucomponents
    component_names = [available_components[i]['name'] 
                            for i in range(len(available_components))]
    components = [model[i:i+2] for i in range(0, len(model), 2)]
    # print('valid model, available components: ',*component_names)
    if not components: # empty model
        return False
    for component in components: 
        if component in component_names:
            pass
        else:
            return False
    if 'al' in components: # check that model has only one 'al' at the beginning
        if model.count('al')>1 or model.index('al')>0:
            return False      
    return True

def find_model_difference(oldmodel,model):
    """
    distinguish component addition, removal from more complex changes

    input::

        oldmodel,   acronym string
        model,      same
    
    output::

        [k],        k one-based index of added components, 
                        negative for subtracted, 
                            all possibilities are listed [k,j,...]
                            for repeated added/removed components 
                        empty list (False), more complex cases
                    None (not a list) if model==oldmodel
    
    no checks on syntax, model names have already been verified.

    Used in mudashed
    """

    # Ensure both strings have even lengths for 2-letter syllables

    # Split strings into lists of 2-letter syllables
    sys1 = [oldmodel[i:i+2] for i in range(0, len(oldmodel), 2)]
    sys2 = [model[i:i+2] for i in range(0, len(model), 2)]

    out = []
    add = False
    # Case 1: Second string is the first plus a syllable
    if len(sys2) == len(sys1) + 1:
        add = True
        for i in range(len(sys2)):
            if sys1[:i] + [sys2[i]] + sys1[i:] == sys2:
                out.append(i) # [possible] index of new component in model
                
    # Case 2: Second string is the first minus a syllable
    elif len(sys1) == len(sys2) + 1:
        for i in range(len(sys1)):
            if sys1[:i] + sys1[i+1:] == sys2:
                out.append(i) # [possible] index of oldmodel component to remove 
    elif model==oldmodel: out=None
    return out, add

def muvalid(string):
    """
    parse function 

    checks that functions are a valid agebraic expressions of vars p[i], i=0...ntot  
        
    Used in tools.read_pardict_from_widgets
    """

    import re
    error_message = ''
    if string.strip() !='': # empty and blank strings are validated 
        pattern = re.compile(r"p\[(\d+)\]") # find all patterns p[*] where * is digits
        test = pattern.sub(r"a",string) # substitute "a" to "p[*]" in s
        try: 
            safetry(test) # throws error if simple algebra cannot be calculated
        except Exception as e:
            if str(e) == "'NoneType' object is not subscriptable": e = "contains undefined method"
            error_message = 'function: {string}: {str(e)}'
    return error_message

def safetry(string):
    """
    returns a float if string can do algebra with safe_list math functions, throws error otherwise

    Used by muvalid (used by read_pardict_from_widgets)
    """

    from numpy import acos,asin,atan,atan2,ceil,cos,cosh,degrees,e,exp,floor,log,log10,pi,radians,sin,sinh,sqrt,tan,tanh
    safe_list = ['a','acos', 'asin', 'atan', 'atan2', 'ceil', 'cos', 'cosh', 'degrees', 'e', 
                 'exp', 'floor', 'log', 'log10', 'pi', 'pow', 'radians', 'sin', 'sinh', 'sqrt', 'tan', 'tanh']
    # 	use the list to filter the local namespace
    a = 0.3
    safe_dict={}
    for k in safe_list:
        safe_dict[k]=locals().get(k)
    return eval(string,{"__builtins__":None},safe_dict)

def rebin(x,y,strstp,pack,e=None):
    """
    rebins x, y [,e] truncated to stopm, last pack multiple 

    input::

        x,      1D (time)
        y,      1D, 2D or 3D
        pack,   > 1, rebinning factor

    ``**kwarg`` = default::

        e = None,   no errors to rebin
                        otherwise same as y

    output::
    
        xr,         array([x[k*pack:k*(pack+1)].sum()/pack 
                                for k in range(int(floor((stop-start)/pack)))])
        strstp,             [start,stop] list of slice indices 
        x[start:stopm],     rebinned value is average 
        y[start:stopm],     same 
        [e[start:stopm]],   same

    use either xr,yr = rebin(x,y,strstp,pack) or xr,yr,eyr = rebin(x,y,strstp,pack,ey)

    Used in mufitplot mucomponents
    """

    from numpy import floor, sqrt, zeros, where
    # yy is a slice of  y, reshape acts as if yy where a deepcopy, y is not modified
    start,stop = strstp
    m = int(floor((stop-start)/pack)) # length of rebinned xb
    mn = m*pack # length of x slice 
    xx =x[start:start+mn] # slice of the first 1d array
    xx = xx.reshape(m,pack) # temporaty 2d array
    xr = xx.sum(1)/pack # rebinned first ndarray
    if len(y.shape)==1:
        yb = zeros(m)
        yy = y[start:start+mn]  # slice row
        yy = yy.reshape(m,pack)  # temporaty 2d
        yr = yy.sum(1)/pack # rebinned row           
        if e is not None:
            ey = e[start:start+mn]   # slice row
            ey = ey.reshape(m,pack)  # temporaty 2d
            er = sqrt((ey**2).sum(1))/pack  # rebinned row - only good for ISIS 
    elif len(y.shape)==2:
        nruns_or_groups = y.shape[0] # number of runs/groups
        yr = zeros((nruns_or_groups,m))
        if e is not None:
            er = zeros((nruns_or_groups,m))
        for k in range(nruns_or_groups): # each row is a run
            yy = y[k][start:start+mn]  # slice row
            yy = yy.reshape(m,pack)  # temporaty 2d
            yr[k] = yy.sum(1)/pack # rebinned row
            if e is not None:
                ey = e[k][start:start+mn]   # slice row
                ey = ey.reshape(m,pack)  # temporaty 2d
                er[k] = sqrt((ey**2).sum(1))/pack  # rebinned row        
    elif len(y.shape)==3:        
        nruns, ngroups, _ = y.shape # number of groups, runs
        yr = zeros((nruns,ngroups,m))
 
        if e is not None:
            er = zeros((nruns,ngroups,m))
        for krun in range(nruns): 
            for jgroup in range(ngroups):  
                yy = y[krun][jgroup][start:start+mn]  # slice 
                yy = yy.reshape(m,pack)  # temporaty 2d
                yr[krun][jgroup] = yy.sum(1)/pack # ebinned row
                if e is not None:
                    ey = e[krun][jgroup][start:start+mn]   # slice row
                    ey = ey.reshape(m,pack)  # temporaty 2d
                    er[krun][jgroup] = sqrt((ey**2).sum(1))/pack  # rebinned row
#                if list(where(er[krun][jgroup]==0)[0]):
#                    print('rebin: zero er!!!')
#                else:
#                    print(where(er[krun][jgroup]==0))
    if e is not None:
        return xr,yr,er
    else:
        return xr,yr

import os
from ipywidgets import VBox, HBox, Layout, Button, HTML, Text, Select, Label, RadioButtons
from traitlets import Any, Bool
# there are import redundances below!

class ValueButton(Button):
    """defines an ipywidget Button with a .value attached"""

    def __init__(self, value=None, *args, **kwargs):
        super().__init__(*args, **kwargs)
        # Add a custom value traitlet
        self.add_traits(value=Any(value))

class BoolRadio(RadioButtons):
    """defines an ipywidget RadioButtons with a Bool .toggled attached"""

    toggled = Bool(default_value=False)

def create_overlay_layout(start='none'):
    """Creates CSS style for the popup backbround"""

    return Layout(
        position='absolute', left='0', top='0',#, right='0', bottom='0',
        background_color='rgba(0, 0, 0, 0.5)', justify_content='center', align_items='flex-start',
        display=start, z_index='9999')

def create_dialog_box_layout():
    """Creates  the ipyw dialog window style"""

    return Layout(
        padding='20px', border='1px solid #ccc', box_shadow='0px 4px 15px rgba(0,0,0,0.3)',
        border_radius='4px', width='560px', background_color='white')

def show_hide_tab(overlay,display_change,tabs):
    """ shows overlay in toggling tabs, on display toggle"""

    overlay.layout.observe(display_change,names='display')
    setattr(overlay.layout, 'display', 'flex')
    kiddos = list(tabs.children)
    kids = list(kiddos[3].children)
    kids[3] = overlay
    kiddos[3].children = kids
    tabs.children = kiddos
    return tabs

def ipyw_select(select,callback):
    """select instrument at psi"""

    finished= False
    def finish(answer): # 
        """when finished, hide overlay, then callback(choice), then is inactive"""

        nonlocal finished
        if finished:
            return
        finished = True
        #select.unobserve(on_selection, names="value") # avoids self generated retriggers
        select.close()
        # Detach first while unobserved: hiding the dialog may trigger other observers
        callback(answer) # call mudahed._on_air(choice), passes on the choice as value

    def on_select(change):
        """true observed callback, calls finish(choice) only if choice is not None"""

        if change["new"] is not None: # when a choice was done
            finish(change["new"])
        
    select.observe(on_select,names='value')

def ipyw_yes_no_dial(title, message, callback):
    """ 
    ask yes or no input

    output::
        
        overlay,    show_hide it  
    """

    from html import escape
    from ipywidgets import HTML, Button, HBox, VBox
    from mujpy.tools.tools import create_overlay_layout, create_dialog_box_layout

    yes = Button(description="Yes")
    yes.style.button_color = '#c0b1ab'

    no = Button(description="No")
    no.style.button_color = '#c0c0c0'

    dialog = VBox(
        [
            HTML(value=f"<h3>{escape(title)}</h3>"),
            HTML(value=escape(message).replace("\n", "<br>")),
            HBox([yes, no]),
        ],
        layout=create_dialog_box_layout(),
    )
    overlay = VBox([dialog], layout=create_overlay_layout())
    finished = False

    def finish(answer): # 
        """when finished, hide overlay, then callback(choice), then is inactive"""

        nonlocal finished
        if finished:
            return
        finished = True
        overlay.layout.display = "none"
        callback(answer)

    yes.on_click(lambda b: finish(True))
    no.on_click(lambda b: finish(False))
    return overlay

def ipyw_warning_dial(title="Warning", message=""):
    """
    warning dialog, with OK button.

    output::

        overlay,    to be displayed in tab Output, ...
                        observe(overlay.layout,names='display') 
                            to toggle tab.selected_index
                        setattr(overlay.layout, 'display', 'flex')
        ok_btn,    click to acknowledge
    """
    
    from mujpy.tools.tools import create_overlay_layout, create_dialog_box_layout
    title_html = HTML(f"<h3>{title}</h3>") #⚠️
    html_message = ""
    from html import escape
    for snip in message.split("\n"):
        html_message += "<p>"+escape(snip)+"</p>"
    message_html = HTML(html_message, layout=Layout(margin='10px 0px 20px 0px'))
    ok_btn = Button(description="OK", layout=Layout(width='100px', align_self='center'))
    ok_btn.style.button_color = '#c0b1ab'
    # Contenitore del dialogo
    dialog_box = VBox([title_html, message_html, ok_btn], layout=create_dialog_box_layout())
    overlay = VBox([dialog_box], layout=create_overlay_layout())
    
    ok_btn.on_click(lambda b: setattr(overlay.layout, 'display', 'none'))
    return overlay

def ipyw_radio_dial(radio, callback, title):
    """
    Display a range of RadioButton in Dialogs and store/cancel the choice when acronym change is ambiguous 

    input::
        
        radio,      a simple RadioButton instance
        title,      the dialog title (works both for add and remove)
        
    output::

        overlay     to be displayed in Log tab with show_hide
        [value]     indirect, from RadioButtons, passed by non observed callback(choice) 
                                                        -> self._on_air(choice)
    """
    
    from mujpy.tools.tools import create_overlay_layout, create_dialog_box_layout

    title_html = HTML(value=f"<h3>{title}</h3>")
    cancel_btn = Button(description="Cancel", layout=Layout(margin='0 5px 0 0'))
    cancel_btn.style.button_color = '#ebd7d7'
    #ok_btn = Button(description="OK", layout=Layout(margin='0 0 0 5px'))
    #ok_btn.style.button_color = '#abc0b1'
    buttons_hbox = HBox([cancel_btn], layout=Layout(justify_content='flex-end', margin='10px 0 0 0'))
    dialog_box = VBox([title_html, radio, buttons_hbox], layout=create_dialog_box_layout())
    overlay = VBox([dialog_box], layout=create_overlay_layout())
    finished = False

    def finish(choice):
        """when finished, housekeeping, then callback(choice), then is inactive"""
        nonlocal finished

        if finished:
            return

        finished = True
        radio.unobserve(on_selection, names="value") # avoids self generated retriggers

        # Detach first while unobserved: hiding the dialog may trigger other observers.
        overlay.layout.display = "none"
        callback(choice) # call mudahed._on_air(choice), passes on the choice as value

    def on_selection(change):
        """true observed callback, calls finish(choice) only if choice is not None"""

        if change["new"] is not None: # when a choice was done
            finish(change["new"]) # passes on the radio value (not index!) as choice 

    radio.observe(on_selection, names="value") # initially observe,
    cancel_btn.on_click(lambda b: finish(None)) # cancel returns choice None as Value for _on_air

    return overlay  

def ipyw_path_file_dial(target_button, callback, path=None, filter_pattern=None, title="<b>1-click select:</b>", preview_callback=None):
    """
    Builds an ipywidget native File Browser in an overlay.
    
    input::

        target_button,      must be a ValueButton
        callback,           the ValueButton specific callback (_on_LG, _on_LF, on_DL) 

    ``**kwargs`` = default::

        path = None,                        folder holding files, 
                                                None is root
        filter_patters = None               file spec shown
        title = "<b>1-click select:</b>"        

    output::
    
        modal_overlay,      overlay
        target_button,      targe_button.value = selected filepath

    Actions flow::

        1. click target_button -> opens modal_overlay.
        2. single click on a file (📄) -> writes path string in target_button.value
                                            and closes modal_overlay.
        * Note: a single click on a folder (📁) navigates inside it.
    """

    from mujpy.tools.tools import create_overlay_layout, create_dialog_box_layout
    def resolve_path():
        value = path() if callable(path) else path
        return os.path.abspath(value if value is not None else os.getcwd())

    current_dir = resolve_path()
        
    if filter_pattern: # if not None make sure it is a list
        if not isinstance(filter_pattern,list): filter_pattern = [filter_pattern]
    #if not os.path.exists(current_dir):
    #    os.makedirs(current_dir, exist_ok=True)

    # Widget di selezione nativo
    file_list_widget = Select(
        options=[],
        layout=Layout(width='100%', height='250px', font_family='monospace') # height='250px'
    )
    
    title_html = HTML(value='')#,layout=Layout(height='16pt'))
    warn_html = HTML(value=f'{title} &nbsp;')
    hspacer = Label(' ',layout={'width':'25%','height':'16pt'})
    close_btn = Button(description="Cancel", layout=Layout(align_self='flex-end', margin='10px 0 0 0'))
    close_btn.style.button_color = '#c0b1ab'
    from ipywidgets import Text
    from html import escape

    folder_name = Text(
        placeholder='New directory name',
        layout=Layout(width='70%'),
    )
    create_btn = Button(description='Create directory')
    folder_controls = HBox([folder_name, create_btn])   
    from ipywidgets import Checkbox

    preview_check = Checkbox(
        value=False,
        description='Also plot selected data without fitting',
        indent=False,
        layout=Layout(
            width='100%',
            display='' if preview_callback is not None else 'none',
        ),
    )
    modal_content = VBox(
            [
                title_html,
                file_list_widget,
                preview_check,
                folder_controls,
                HBox([warn_html, hspacer, close_btn]),
            ],
            layout=create_dialog_box_layout(),
            )
    
    modal_overlay = VBox([modal_content], layout=create_overlay_layout())
   
    state = {
        'current_dir': current_dir,
        'initial_dir': current_dir,
        'ignore_observe': False,  # Flag per evitare loop durante il ripopolamento della lista
    }

    def populate_list():
        state['ignore_observe'] = True
        try:
            items = os.listdir(state['current_dir'])
        except Exception:
            items = []
            
        directories = []
        files = []
        
        if os.path.dirname(state['current_dir']) != state['current_dir']:
            directories.append('📁 ..')
            
        for item in sorted(items):
            full_path = os.path.join(state['current_dir'], item)
            if os.path.isdir(full_path):
                directories.append(f"📁 {item}")
            elif os.path.isfile(full_path):
                if filter_pattern:
                    # if not isinstance(filter_pattern,list): filter_pattern = list(filter_pattern)
                    for pattern in filter_pattern:
                        ext = pattern.replace('*', '')
                        if item.endswith(ext):
                            files.append(f"📄 {item}")
                else:
                    files.append(f"📄 {item}")
                    
        # Reset della selezione a None prima di cambiare le opzioni per forzare l'evento al prossimo clic
        file_list_widget.value = None
        file_list_widget.options = directories + files
        title_html.value = f"<small>Path: <b style='color:#2196F3;'>{state['current_dir']}</b></small>"
        state['ignore_observe'] = False

    def create_directory(button):
        name = folder_name.value.strip()

        # Accept a single directory name inside the current directory.
        if (
            not name
            or name in {'.', '..'}
            or os.path.basename(name) != name
        ):
            warn_html.value = 'Please enter a single directory name.'
            return

        destination = os.path.join(state['current_dir'], name)

        try:
            os.mkdir(destination)
        except OSError as exc:
            warn_html.value = escape(str(exc))
            return

        state['current_dir'] = destination
        folder_name.value = ''
        warn_html.value = f'{title} &nbsp;'
        populate_list()

    create_btn.on_click(create_directory)

    def handle_selection_change(change):
        """Loads or selects folder on single click"""
        if state['ignore_observe']:
            return
            
        selected_raw = change['new']
        if not selected_raw:
            return
            
        clean_name = selected_raw[2:]
        
        if selected_raw.startswith('📁'):
            # NAVIGAZIONE IMMEDIATA: Entra nella cartella al singolo clic
            if clean_name.startswith('..'):
                state['current_dir'] = os.path.dirname(state['current_dir'])
            else:
                state['current_dir'] = os.path.join(state['current_dir'], clean_name)
            populate_list()
            index=3
            
        elif selected_raw.startswith('📄'):
            filename = os.path.join(state['current_dir'], clean_name)
            preview = preview_check.value

            target_button.value = filename
            callback(None)
            modal_overlay.layout.display = 'none'

            if preview and preview_callback is not None:
                preview_callback(filename)

    # Sfrutta l'observe sul valore nativo, incredibilmente robusto ed esente da latenze JavaScript
    file_list_widget.observe(handle_selection_change, names='value')
    
    def open_dialog(button):
        initial_dir = resolve_path()

        if initial_dir != state['initial_dir']:
            state['initial_dir'] = initial_dir
            state['current_dir'] = initial_dir

        preview_check.value = False
        populate_list()
        modal_overlay.layout.display = 'flex'

    target_button.on_click(open_dialog)
    close_btn.on_click(lambda b: [callback(b), setattr(modal_overlay.layout, 'display', 'none')])

    
    return modal_overlay, target_button

def fetch_PSI_data(year,area,run_start,run_stop,datapath):
    """
    equivalent of musruser.psi.ch fetching datafiles from cgi-bin/SearchDB, using the same process
    
    input::
    
        year,       yyyy string
        area,       lowcase instrument
        run_start,
        run_stop,   integers
        datapath,   to store dafiles

    further info::

        PSI datapath = '/psi.ch/group/lmu/public/data/'
        ------------------table of data names------------------
        nnnn is leading zero run number
        lem 2006- lem06_his_nnnn.root           <- does this become the standard?
        ins 200x-2009 deltat_pta_ins_nnnn.bin ins:x gps:3 ltf:4 dolly:3 gpd:3 
        ins 2009-2022 deltat_tdc_ins_nnnn.bin ins gps dolly gpd, ltf 2009-2017 flame 2019-2022
        hifi 2012-2022 tdc_hifi_yyyy_nnnnn.mdu notice 5 digit run number 
        ins 2023-202x deltat_tdc_ins_yyyy_nnnn.root ins:x dolly:4 vms:- hifi:-
        gps 2023- deltatbc_tdc_gps_yyyy_nnnn.root 
        flame 26- flameyy_his_nnnn.root          <- does this become the standard?

    Used by mudashed
    """
   
    import requests
    import tarfile

    musruser_url = 'http://musruser.psi.ch/cgi-bin/SearchDB.cgi' 
    nruns = run_stop - run_start + 1
    form_data = {
                'go':'Search',
                'Rmin':str(run_start),
                'Rmax':str(run_stop),
                'YEAR':year,
                'AREA':area}
    s = requests.get(musruser_url,params=form_data)
    t = s.text
    st = 'Chk'
    sp = '"'
    dk = 29
    form_data = {'go':'TAR',
                 'FORMAT':'MusrRoot',
                 "Counter":str(nruns)}
    for k in range(nruns):
        if k==9: dk += 1
        chk = st+str(k+1)
        k1 = t.find(chk)+dk
        k2 = t.find(sp,k1)
        path = t[k1:k2]
        form_data[chk]= path

    with requests.get(musruser_url,params=form_data, stream=True) as r:
        with tarfile.open(fileobj=r.raw,mode="r|gz") as tar:
            tar.extractall(path=datapath)
        return r.raise_for_status()


def get_recent_files(directory):
    """ report PSI fetched files from out.txt """
    import os

    with open(os.path.join(directory,'out.txt'),'r') as f:
        next(f)
        string = f.readline()
    return [os.path.split(chunk)[1] for chunk in string.split(' ') if chunk[1:4]=='psi'] 

def make_copy(test):
    """
    copy groups and, in case, the tests data of type test

    input::

        test,   string or None, 'GPS','LEM'
                    selects no test or two available data sets
                    'gps', case insensitive, is standard

    Used by package and mudashed
    """

    from importlib import resources
    from os import getcwd, access, W_OK, listdir, mkdir, remove
    from os.path import join, isdir, islink, isfile
    from shutil import copyfile as cp

    # copy grp files
    startup_path = getcwd()
    writeable = access(startup_path, W_OK)
    grp_dir = join(startup_path,"groups")
    if writeable:
        if not isdir(grp_dir): mkdir(grp_dir)
        for file in listdir(resources.files("mujpy.tests").joinpath("groups")):
            srcfile = resources.files("mujpy.tests").joinpath("groups").joinpath(file)
            destfile = join(grp_dir,file)
            if not isfile(destfile): cp(srcfile,destfile)

        # copy      return True
        if test:
            fit = "fit_"+test.lower()
            fit_dir = join(startup_path,"fit")
            if islink(fit_dir): remove(fit_dir)
            if isdir(fit_dir): # clean it up
                for file in listdir(fit_dir):
                    pathfil = join(fit_dir,file) 
                    remove(pathfil)
            else: # make it  
                mkdir(fit_dir)
            for file in listdir(resources.files("mujpy.tests").joinpath(fit)):
                srcfile = resources.files("mujpy.tests").joinpath(fit).joinpath(file)
                destfile = join(fit_dir,file)
                cp(srcfile,destfile)

   #         copy data files
            data = "data_"+test.lower()
            data_dir = join(startup_path,"data")
            if islink(data_dir): remove(data_dir)
            if isdir(data_dir):  # clean it up
                for file in listdir(data_dir):
                    pathfil = join(data_dir,file) 
                    if isfile(pathfil): remove(pathfil)
            else: # make it
                mkdir(data_dir)
            for file in listdir(resources.files("mujpy.tests").joinpath(data)):
                srcfile = resources.files("mujpy.tests").joinpath(data).joinpath(file)
                destfile = join(data_dir,file)
                cp(srcfile,destfile)
            return data_dir
        else:
            return True
    else:
        return False

# DOCGROUPS: gradient tools

def int2_multirun_grad_method_key(dashboard,the_model,nruns):
    """
    methods_keys for analytic gradients [not refurbished, deprecated?]

    input::

        dashboard, dict structure
        the_model, mumodel instance of global fit 
        nruns,     numer of runs in the suite
    
    output::

        minuit_ordered_grad_list 
        i.e. a list of lists [k,n,j,grad_bndmthd,dkey])], one for each minuit internal parameter p[m] 
                k n j are indices of run, component and parameter for which 
                dkndj_bndmthd is the <module> that computes the derivative of component n in run k with respect to parameter j 
                    (if par are the parameters for component n in run k, then dkndj_bndmthd(x,*par) calculates the derivative) 
                djdm is a <module> that computes the derivative of the user funct (e.g. "p[0]*p[21]') with respect to p[m]
                    (then djdm(p) is the value of the derivative)
        The products of these derivatives is sparse, i.e. non zero only for few values k,n,j
        The present method identifies each and every set of indices (k,n,j) for which the product
              gg_nj = dkndj_bndmthd(x,*par)*djdm(p) != 0       
        --------------------------- Usage
        To generate chisquare grad values for all minuit parameters, in order to optimize numpy miniut calculations;
        mucomponents _add_multirun_grad_ uses the 2D array      
                      gg = sum_n,j gg_nj 
        and multiplies it by the 2D array dcdf = 2(f-y)/e^2
        The m-th component of the chisquare gradient is sum(dcdf*gg,axis=None)
        -------------------------- General equation

    Assuming asymmetry data end errors y(k;i), ey(k;i), chisquare gradient is::

        dcdf =  sum_i,k {2(sum_n y_n(k;i,*par(k,n))-y(k;i))/ey(k;i)^2} * 
                sum_n,j {partial y_n(k;i,*par(k,n)/partial par[k,n,j]} * 
                {partial par[k,n,j]/partial p[m]}
        
        dcdf * sum_n,j  dkndj * djdm        
    """

    from mujpy.tools.tools import get_functions_in, diffunc, get_indices, get_number_minuit_internal
    from mujpy.tools.tools import translate_multirun, set_key 
    # first generate dmethod_keys
    # dmethod_keys contains [[m_d,keys]...[m_d,keys]], as many as the model components (e.g. 2 for mgbl)
    # m_d is [method] if no derivative is required (e.g. bl) 
    # or [method, derivative_method] if derivative is required (e.g. mg)  
    # keys is [runkeys,...,runkeys] such that
    # par = [key(p) for key in runkeys] and method(x,*par) and derivative_method(self._x_,*par) produce the additive component for that run
    model = dashboard['model_guess']
    names = [component['name'] for component in model] 
    n_locals =  [pardict["local"] for pardict in dashboard["globpardicts_guess"]].count(True)
    n_globals = len(dashboard["globpardicts_guess"])-n_locals
    kloc = n_globals+n_locals

    functions_in = get_functions_in(model,kloc-1) # functions_in are the user func strings of the single-run model 
    functions_out = translate_multirun(functions_in,n_locals,kloc,nruns)  # user func strings of the multirun model
    minuit_ordered_grad_list = [[] for x in range(get_number_minuit_internal(nruns,n_globals,n_locals,model))] # this is the empty output container
    for n_component, (component, component_name) in enumerate(zip(functions_out,names)): # the order is model components, runs, component parameter
        for k_run, run_component in enumerate(component):
            for j_parameter, func in enumerate(run_component):
                dfuncs, indices = diffunc(func)  # es func = 'p[0]*p[7]', dfuncs = ['p[7]','p[0]'] indices = [0,7]
                for dfunc,m_minuit_parameter, in zip(dfuncs,indices):               
                    grad_bndmthd = lambda x, *par, gname='_grad_'+component_name+'_'+str(j_parameter)+'_' : the_model.__getattribute__(gname)(x,*par)
                    grad_bndmthd.__doc__ = '"""'+'_grad_'+component_name+'_'+str(j_parameter)+'_"""'
                    # if e.g. component_name is 'bl'  methods must exist called _grad_bl_0_, _grad_bl_1_ ...  
                    grad_list = minuit_ordered_grad_list[m_minuit_parameter]
                    grad_list.append([k_run,n_component,j_parameter,grad_bndmthd,set_key(dfunc)]) 
    return minuit_ordered_grad_list

def diffunc(func):
    """
    derivative of func with respect to p[k]

    input:: 

        func,   function, e.g. 'p[0]*(1-p[1])'
                    up to 3 parameters 
                    (easily extended)

    output:: 

        [f0,f1,f2l,     derivatives w.r.to p[k]
                            f0 first p[k], f1 second,etc.
        ind,            list of k indices in p[k]
        
    grad method used in tools
    """
    from mujpy.tools.tools import get_indices
    from sympy import symbols,diff,sympify,simplify
    from sympy import sin,cos,exp, sqrt,atan,pi
    # identify variables
    # first identify indices
    func = func.replace('abs','Abs').replace('arctan','atan')
    indices  = get_indices(func)
    ind = [int(k) for k in indices]
    if len(indices)==0: # no indices, func is the empty string
        return ['0'],ind
    elif len(indices)==1: # one index
        x = symbols('x')
        p0 = 'p['+indices[0]+']'
        fun = func.replace(p0,'x') # function of x
        f0 = str(diff(sympify(fun),x)).replace('x',p0).replace('Abs','abs').replace('atan','arctan')
        return [f0],ind
    elif len(indices)==2:  # two index
        x,y = symbols('x,y')
        p0,p1 = 'p['+indices[0]+']','p['+indices[1]+']'
        fun = func.replace(p0,'x').replace(p1,'y') # function of x,y
        f0 = str(sympify(diff(fun,x))).replace('x',p0).replace('y',p1).replace('Abs','abs').replace('atan','arctan')
        f1 = str(sympify(diff(fun,y))).replace('x',p0).replace('y',p1).replace('Abs','abs').replace('atan','arctan')
        return [f0,f1],ind
    elif len(indices)==3:   # three index
        x,y,z = symbols('x,y,z')
        p0,p1,p2 = 'p['+indices[0]+']','p['+indices[1]+']','p['+indices[2]+']'
        f0 = str(sympify(diff(fun,x))).replace('x',p0).replace('y',p1).replace('z',p2).replace('Abs','abs').replace('atan','arctan')
        f1 = str(sympify(diff(fun,y))).replace('x',p0).replace('y',p1).replace('z',p2).replace('Abs','abs').replace('atan','arctan')
        f2 = str(sympify(diff(fun,z))).replace('x',p0).replace('y',p1).replace('z',p2).replace('Abs','abs').replace('atan','arctan')
    # could be extended to four, five ...
        return [f0,f1,f2],ind

def calculate_residues_fft(the_fit, runs, include_components, lb):
    """Calculate unphased complex spectra from rebinned-count asymmetries."""

    from numpy import (
        asarray, atleast_2d, allclose, diff, exp, fft, isfinite,
    )

    suite = the_fit.suite
    model = the_fit.the_model
    runs = tuple(runs)
    flags = tuple(bool(flag) for flag in include_components)

    if not runs or any(k < 0 or k >= suite.nruns for k in runs):
        raise ValueError('Select valid runs from the fitted suite.')

    if not isfinite(lb) or lb < 0:
        raise ValueError('LB must be finite and non-negative.')

    limits, message = derange(
        the_fit.dashboard['fit_range'],
        suite.histoLength - 1,
    )
    if message:
        raise ValueError(str(message))

    tup = (
        int(limits[0]),
        int(limits[1]),
        int(limits[2]) if len(limits) >= 3 else 1,
    )

    # Rebin grouped counts, then calculate asymmetries.
    # This also restores the complete component mask.
    model._rebin_(tup, the_fit.lastfits)

    t = asarray(model._x_, dtype=float).copy()
    y = atleast_2d(asarray(model._y_, dtype=float))
    e = atleast_2d(asarray(model._e_, dtype=float))

    if t.ndim != 1 or t.size < 2:
        raise ValueError('FFT requires at least two time bins.')

    dt = float(t[1] - t[0])

    if (
        not isfinite(t).all()
        or dt <= 0
        or not allclose(diff(t), dt, rtol=1e-8, atol=1e-12)
    ):
        raise ValueError(
            'FFT requires uniformly spaced, increasing times.'
        )

    full = atleast_2d(asarray(
        model._add_plot_(t, the_fit.lastfits),
        dtype=float,
    )).copy()

    model._fft_init(flags)

    try:
        partial = atleast_2d(asarray(
            model._add_plot_(t, the_fit.lastfits),
            dtype=float,
        )).copy()
    finally:
        model._include_all_()

    ngroups = len(suite.groups)
    expected = (suite.nruns * ngroups, t.size)

    if any(a.shape != expected for a in (y, e, full, partial)):
        raise ValueError(
            f'Expected FFT input shape {expected}; got '
            f'y={y.shape}, e={e.shape}, full={full.shape}, '
            f'partial={partial.shape}.'
        )

    # Preserve the model's parameter mapping; select rows afterwards.
    rows = [
        krun * ngroups + kgroup
        for krun in runs
        for kgroup in range(ngroups)
    ]

    residues = y[rows] - partial[rows]
    remaining = full[rows] - partial[rows]
    reference = full[rows]

    if not all(
        isfinite(a).all()
        for a in (residues, remaining, reference)
    ):
        raise ValueError('FFT input contains non-finite values.')

    # Preserve your hypergaussian apodization and normalization.
    window = exp(-((t - t[0]) * lb)**3)
    window /= window.sum() * dt
    nfft = 2 * t.size

    from difflib import SequenceMatcher
    from re import match

    scan = getattr(the_fit, 'scan', None) or 'Run #'
    scan_kind = str(scan[0] or 'R').strip()[0].upper()

    def scan_label(run):
        """Format the scan metadata; run numbers are already in the label."""
        getters = {
            'T': run.get_temp,
            'B': run.get_field,
            'O': run.get_orient,
        }

        if scan_kind not in getters:
            return ''

        text = str(getters[scan_kind]()).strip()

        if scan_kind == 'O':
            return f'Orient={text}'

        result = match(
            r'([-+]?(?:\d+(?:\.\d*)?|\.\d+)'
            r'(?:[eE][-+]?\d+)?)\s*(.*?)\s*$',
            text,
        )

        if result is None:
            return f'{scan_kind}={text}'

        value = float(result.group(1))
        unit = result.group(2)

        if scan_kind == 'T' and unit in ('', 'K'):
            return f'T={value:.1f}K'

        if scan_kind == 'B':
            conversion = {'G': 0.1, 'mT': 1.0, 'T': 1000.0}

            if unit in conversion:
                return f'B={value * conversion[unit]:.1f}mT'

        return f'{scan_kind}={text}'

    labels = []
    titles = []

    for krun in runs:
        run = suite._the_runs_[krun][0]
        number = '+'.join(str(n) for n in suite.runs[krun])
        scan_text = scan_label(run)
        titles.append(get_title(run).split())

        for group in suite.groups:
            label = f'#{number}'

            if scan_text:
                label += f' | {scan_text}'

            if ngroups > 1:
                label += (
                    f" [{group['forward']} - {group['backward']}]"
                )

            labels.append(label)

    # Keep common title words in their original order.
    common = titles[0]

    for words in titles[1:]:
        matcher = SequenceMatcher(
            None, common, words, autojunk=False,
        )
        common = [
            word
            for block in matcher.get_matching_blocks()
            for word in common[block.a:block.a + block.size]
        ]

    common_title = ' '.join(common)

    components = the_fit.dashboard['model_guess']
    subtracted = [
        f"{component['name']}{component.get('label', k)}"
        for k, (component, include) in enumerate(zip(components, flags))
        if include and component['name'] != 'al'
    ]

    return {
        'fit': the_fit,
        'runs': runs,
        'flags': flags,
        'lb': float(lb),
        'dt': dt,
        'nyquist': 0.5 / dt,
        'frequency': fft.rfftfreq(nfft, d=dt),
        'residues': fft.rfft(
            residues * window, n=nfft, axis=-1,
        ),
        'remaining': fft.rfft(
            remaining * window, n=nfft, axis=-1,
        ),
        'reference': fft.rfft(
            reference * window, n=nfft, axis=-1,
        ),
        'labels': labels,
        'title': ' | '.join(
            part
            for part in (
                common_title,
                'Residues FFT',
                'subtracted: ' + (
                    ', '.join(subtracted) if subtracted else 'none'
                ),
            )
            if part
        ),
        'phase_cache': None,
    }


def residues_fft_view(cache, frequency_range, spectrum='real'):
    """Prepare a display interval without repeating the FFT."""

    from numpy import (
        asarray, empty_like, flatnonzero, isfinite, abs as nabs,
    )

    if spectrum not in ('real', 'imag', 'power'):
        raise ValueError('Unknown FFT spectrum selection.')

    start, stop = frequency_range
    selected = flatnonzero(
        (cache['frequency'] >= start)
        & (cache['frequency'] <= stop)
    )

    if not selected.size:
        raise ValueError(
            'No Fourier bins in this range; widen the range.'
        )

    first = int(selected[0])
    last = int(selected[-1]) + 1
    band = slice(first, last)

    frequency = cache['frequency'][band]
    raw = cache['residues'][:, band]
    theory = cache['remaining'][:, band]

    # Power does not require phase correction.
    if spectrum == 'power':
        return {
            'frequency': frequency,
            'data': nabs(raw)**2,
            'model': nabs(theory)**2,
            'spectrum': spectrum,
            'warning': '',
        }

    key = (first, last)
    phase_cache = cache['phase_cache']

    if phase_cache is None or phase_cache['key'] != key:
        phased_data = empty_like(raw)
        phased_model = empty_like(theory)
        phases = []
        skipped = 0

        for k, reference in enumerate(cache['reference'][:, band]):
            scale = nabs(reference).max()

            flat = (
                reference.size < 3
                or scale == 0
                or nabs(reference[1:] - reference[:-1]).sum()
                   <= 1e-12 * scale
            )

            if flat:
                p0 = p1 = 0.0
                skipped += 1
            else:
                _, p0, p1, _ = autops(reference.copy(), 'acme')

                if not isfinite(asarray([p0, p1])).all():
                    raise ValueError(
                        f"Autophase failed for {cache['labels'][k]}."
                    )

            phased_data[k] = ps(raw[k], p0=p0, p1=p1)
            phased_model[k] = ps(theory[k], p0=p0, p1=p1)
            phases.append((p0, p1))

        phase_cache = {
            'key': key,
            'data': phased_data,
            'model': phased_model,
            'phases': phases,
            'warning': (
                f'Phase correction skipped for {skipped} flat or '
                'too-short reference spectra.'
                if skipped else ''
            ),
        }
        cache['phase_cache'] = phase_cache

    return {
        'frequency': frequency,
        'data': getattr(phase_cache['data'], spectrum),
        'model': getattr(phase_cache['model'], spectrum),
        'spectrum': spectrum,
        'warning': phase_cache['warning'],
    }


"""
 REMEMBER: TOOLS METHODS DO NOT NEED TO IMPORT OTHER TOOLS METHODS!
     MAY REMOVE ALL from tools.tools import ... some are already
     useful though: 'grep "import mthd" tools.py' shows tools using it
"""

