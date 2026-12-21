class suite(object):
    """
    A suite class, file read through musr2py (bin, mdu), muroot2py (root, old and MusrRoot), muisis2py (nxs)

    __init__ input::
     
        datafile path to a prototype datafile for present experiment
        runlist, a string of runs in a shorthand notation
            csv or csv + first:last [last:first:-1] when last<first
            add run directive run1+run2+run3 can be used only in csv shorthand
        grp_calib = list of dicts, keys 'forward', 'backward', 'alpha'
            forward, backward are string in shorthand notation: 
                csv or csv + first:last
            alpha is float
        offset string with integer, first good bin from t = t0 bin 
        startuppath and mplot presently unused
        console = print, default
            mudashed invokes suite passing console = self.log to write on board output
            tests.py invoke suite without console kwarg, to print on stdout

    and calculates t = 0

    * suite loads each data run as instance of musr2py, muroot2py, muisis2py 
    * defines self._the_runs_ as a list of lists of class instances::

        self._the_runs_[k]  is a list of class instances whose data must be added

    * all classes provide equivalent methods (syntax of MuSR_td_PSI_bin)
    * ISIS and root data are np.array
    * from 2023 PSI has only root file type
    * all classes provide T info and instrument identification
    * different Instruments/Facilities require different methods for setting t0, specifically::

        prompt peak for PSI bulk musr
        muedge for ISIS
        self identified for LEM
        unknown for HIFIf'************  E: {path_and_filename} does not exist!'
                         #012345678901234

    suite methods::
    
        self.alpha value is used for normal fit, in calibration fits alpha is a fit parameter
        self.grouping is a list of dictionaries for forward, backward groups and their alpha values
            grouping forward and backward are np array of 0 based indices of detectors
            tools get_grouping does the translation
        self.timebase returns time, always a 1d np array
        self.single_for_back_counts(krun,kgroup) acts on runs to provide
            yforw, ybackw sums over forward, backward detectors 
            background_forw, background_back their backgrounds (PSI) or zero (ISIS) 
            yfm, ybm are <(yi -background_i)*exp(t/tau)>,  
                    i = [forw], [backw] (works also for ISIS)
            allows mucomponents to compute on-the-fly asymmetry for Minuit alpha fit
        self.asymmetry_single  time, asymm, asyme (std), 
                    1d arrays, with self.grouping[k]['alpha']
                    invokes single_for_back_counts
    """ 

    def __init__(self, 
                 datafile, 
                 runlist, 
                 grp_calib,
                 offset,
                 startuppath,
                 console = 'print',
                 mplot = False,
                 caller = None,
                 ):
                 
        """
        __init__ for the suite class, 

        invoked from command line or in the mudashed gui 
        (no if __name__ == '__main__')
        inputs: see the suite docstring for details  
        """

        from mujpy.tools.tools import derun
        import json
        import os
        from mujpy import __file__ as MuJPyName
        from mujpy._version import __version__
        self.__version__ = __version__
        # print('__init__ now ...')
        self.offset = int(offset) # offset belongs to suite, that needs it for asymmetries
        self.groups = grp_calib
        self.console_method = console # either 'print' for scripts or 'self.log' for mudashed calls, eg. from jupyter-lab or ipython
        self.mplot = mplot

        self.firstbin = 5 # common to all data file specs, to evaluate background for subtraction 
        self.loadfirst = False  # non initialized trivialities in the present instance of self.suite
        self._the_runs_ = [] # initialized to empty
#        with open(suite_input_file,"r") as f:
#            suite_input_json = f.read()
#            suite_input = json.loads(suite_input_json)
        try:
            self.console('******************* SUITE *********************')
                # self.console('debug')
        except ValueError as e:
            print(f'************  E: {str(e)}\nno suite.console!')
            return  # with no console error message, it means no console

        # determine number of runs, filenames etc.
            #######################
            # decode the run string
            #######################           
        self.runs, errmsg = derun(runlist) # self.runs is a list of lists of run numbers (string)
        if errmsg is not None: # derun error, needed for command call, redundant for mudashed call
            self.return_string = f'************  E: Run list syntax error? {errmsg}. You typed: {runlist}'
                                  #012345678901234
            if caller == None:
                self.console(self.return_string)
            return  # with console error message

        self.nruns = len(self.runs) # same number, before loading, as len(self._the_runs_) after loading
        # mind, self.runs and self.nruns are wishlist. must be validated by load_runs
        
        if os.path.isfile(datafile):
            self.datafile = datafile
            self.__datapath__ = os.path.dirname(os.path.abspath(datafile))
            if self.datafile[-4:]=='root':
                self.thermo = 0 # sample thermometer is always a single value list
            elif self.datafile[-3:]=='bin': 
                self.thermo = 1 # sample thermometer is 1 on gps (check or adapt to other instruments)
            elif self.datafile[-3:]=='mdu':
                self.thermo = 1 # sample thermometer is 1 on gps (check for hifi)
#            self.loadfirst = True
        else:
            self.return_string = f'************  E: File {datafile} not found'
            if caller == None:
                self.console(self.return_string)
            return  # with console error message

        self.__startuppath__ = os.getcwd()

        # REMEMBER! ../ does not work if it points outside the directory where jupyterlab is launched from
        if not os.path.exists(self.__startuppath__+os.sep+'fit'+os.sep):
            os.mkdir(self.__startuppath__+os.sep+'fit'+os.sep)
        self.__fitpath__ = self.__startuppath__+os.sep+'fit'+os.sep
        if not os.path.exists(self.__startuppath__+os.sep+'csv'+os.sep):
            os.mkdir(self.__startuppath__+os.sep+'csv'+os.sep)
        self.__csvpath__ = self.__startuppath__+os.sep+'csv'+os.sep
        if not os.path.exists(self.__startuppath__+os.sep+'cache'+os.sep):
            os.mkdir(self.__startuppath__+os.sep+'cache'+os.sep)
        self.__cachepath__ = self.__startuppath__+os.sep+'cache'+os.sep
        # reverse of tools get_grouping is tools get_group
        
        # now create the suite 
        self.return_string = self.load_runs(self.runs) # load_runs accepts list of lists
        if self.return_string[0] != '*' or caller == None:
            self.console(self.return_string) # for successful load or command line / script calls

    def console(self, string):
        """Write through the supplied console callback, or print."""

        if self.console_method == "print":
            print(string)
        else:
            self.console_method(string)    

    def add_runs(self,runs,k):
        """
        loads one or more runs to be added together

        input::
            
            runs     either self.runs or new_runs
            k        index in self.runs, a list of lists
                        of integer-run-number strings
                     

        output::

                -1      and quits if musr2py, muroot2py or muisis2py complain, 
                bool    otherwise
            by means of murs2py, muisis2py or muroot2py.

        checks each datafile in the internal list 
        """

        from mujpy.tools.tools import get_datafilename, get_title, short_path#, tk_error
        from os.path import isfile
        
        def instrument(run_): # used by 'PSI' bin and mdu files
            # datafilename, e.g. deltat_tdc_gps_0001.bin, contains '_instrument name_'
            instruments = ['gps','gpd','dolly','flame','ltf','hifi','vms','lem',
                           'mus','emu','hif','arg','chr']
            instrument = None
            for instr in instruments: 
                if (instr in run_.Filename() or 
                    instr.upper() in run_.Filename()):
                    instrument = instr.upper()
                    break
            return instrument

        runadd = [] # will contain either a single run or more runs to be added 
        for j,run in enumerate(runs[k]): # run is a single run number string
            path_and_filename =  get_datafilename(self.datafile,run)
            if not isfile(path_and_filename): 
                return False, f'************  E: {path_and_filename} does not exist!'
                               #012345678901234
            # PSI cases
            facility = 'PSI'
            if self.datafile[-4:]=='root': # 
                from mujpy.muroot2py.muroot2py import muroot2py as rootload 
                run_ = rootload(path_and_filename)
                if run_.read_not_OK: return False, '************  E: uproot error {run.read_not_OK}'
                                                     #012345678901234
            elif self.datafile[-3:] in ['bin','mdu']:
                from mujpy.tools.tools import Psiload as psiload
                # overloads the .get_facility() method
                run_ = psiload()
                readOK = run_.read(path_and_filename)
                if readOK: return False, '************  E: MuSR_td_PSI_bin error {readOK}'
                                         #012345678901234
            elif self.datafile[-3:]=='nxs': 
                from mujpy.muisis2py.muisis2py import munxs2py as isisload
                try: 
                    run_ = isisload(path_and_filename)
                    read_ok = True
                    facility = 'ISIS'
                except Exception as e:
                    return False, '************  E: Nexus error '+str(e)
                                  #012345678901234


            if j or k: # not the first in runadd list, or not the first run in runlist
                dif_nhs = ( self.numhis != run_.get_numberHisto_int() )
                dif_bwt = ( self.binwidth != run_.get_binWidth_ns() )
                dif_t0 = not self.promptfit(run_,check=True) # checks only prompt consistency, does not overwrite
                if dif_nhs:
                    string = f'************  W: File {path_and_filename} has wrong histoNumber {numhis}'
                              #012345678901234
                elif dif_bwt:
                    string = '************  W: File {} has wrong binWidth {:.2f}'.format(path_and_filename,binwidth)
                              #012345678901234
                elif dif_t0 : 
                    string = f'************  W: File {path_and_filename} has different t0!'
                              #012345678901234
                if dif_nhs or dif_bwt or dif_t0:
                    return False, string
                else:
                    runadd.append(run_) # appends another run to runadd
                    runs_added = run 
            else: # this is j==0 and k==0 # first run in run list and inner list
                self.numhis = run_.get_numberHisto_int()
                self.binwidth = run_.get_binWidth_ns() 
                self.histperiods = 1 if ( facility == 'ISIS' or 
                                         self.datafile[-3:] in ['bin','mdu']) else len(run_.get_RedGreen_offsets()) # are there RedGreen copies (self.histperiods>1)?
                self._the_instrument_ = instrument(run_) # creates _the_instrument_
                self._the_facility_ = facility # creates _the_facility_
                self.grouping = [] # reproduce the same with arrays of histogram numbers, done by tools get_grouping
                    # grp_calib is a list of dictionaries, one per group, with keys 'forward,'backward','alpha'
                    # where groups may be in shorthand notation
                self.LEM_back_subt = False
                if self._the_instrument_ == 'LEM' and run_.get_histo_fromt0_vector(self.numhis-1)[0]:
                    # in single_for_back_count use next eight background subtracted histo
                    self.console('                            using corrected LEM histograms 8,9,10,11,12,13,14,15') 
                    self.LEM_back_subt = True
                if self.store_groups():   # checks that grp dicts are consistent with datafile
                    #from time import perf_counter
                    #start = perf_counter()
                    # promptfit takes ~0.1 s per histogram on bulkmusr
                    if self.promptfit(run_): # j=0 and k=0, first promptfit, first run in first runadd list
                        # defines also self.time
                        # check = False, saves self.nt0, self.dt0 
                        runadd.append(run_)   # appends first run to runadd
                        runs_added = run
                        self.loadfirst = True
                    else:
                        string = '************   E: Untracked wrong first promptfit (e.g. empty data?)'
                                 #012345678901234
                        return False, string
                else:
                    string = '************  E: suite exits without data, incompatible grp and datafile'
                             #012345678901234
                    return False, string

        self._the_runs_.append(runadd) # appends a runadd list to the list
        filename_short = short_path(path_and_filename,self.__startuppath__) 
        title = get_title(run_)
        self.console(f'{filename_short} loaded, run {runs_added}: {title}')

        self._resize_backgrounds()

        if self._the_runs_[0][0].get_facility().upper() != 'ISIS':
            # only needed for string (background per bin) which is 0!
            tup = (0,self.histoLength,1)
            _,_,_,_,_,string = self.slice_for_back_counts(k,-1,tup) # 0.07 s per MusrRoot file on pc34 
            self.console(string)#

        return True, ''

    def _resize_backgrounds(self):
        """Resize background storage, preserving existing run rows."""
        from numpy import zeros

        nruns = self.nruns
        numhis = self.numhis if nruns else getattr(self, 'numhis', 0)

        for name in ('back_f', 'back_b'):
            previous = getattr(self, name, None)
            backgrounds = zeros((nruns, numhis))

            if previous is not None:
                rows = min(previous.shape[0], nruns)
                columns = min(previous.shape[1], numhis)
                backgrounds[:rows, :columns] = previous[:rows, :columns]

            setattr(self, name, backgrounds)

    def load_runs(self,runs):
        """
        load musr2py. muroot2py or muisis2py instances stored as a list of lists [[runs to add], ...]::

        input::

            runs        either self.runs or new_runs, list of lists

            a single run is self._the_runs_[0][0]
            the k-th run of a suite of single runs is self._the_runs_[k][0]
            the j-th run to add into the k-th "addrun" of a suite is self._the_runs_[k][j]

        Invoked after creating a suite instance, it prints backgrounds on console
        """

        for k in range(len(runs)):#  self.runs is a list of lists of run number stringsto add
            add_OK, string = self.add_runs(runs,k)
            if not add_OK:
                if k==0: 
                    self.nruns = k
                    self.runs = []
                    return string
                else:
                    runs = ', '.join([self.runs[k][0] for k in range(k)])
                    string += f'\nWarning: loaded runs {runs}, run {self.runs[k][0]} not loaded'
                    for j in range(self.nruns-1,k-1,-1):
                        self.runs.pop(j)
                    self.nruns = k
                    return string
                  # this code reads and returns a read_ok code

        return ' '        
 
        #return read_ok # False with console error message in add_runs
   
    def append_runs(self,runs_add):
        """adds runs_add to existing suite instance

        input::
            
            runs_add    list of list of runs to add

        mere wrapper? 
        """

        try:
            self.load_runs(runs_add)
            string = ''
            self.nruns = len(self._the_runs_)
            for r in runs_add:
                self.runs.append(r)
        except Exception as e:
            string = str(e)
            
        return string

    def pop_runs(self,runs_pop):
        """removes runlist_addition from existing suite instance"""

        try:
            if self.runs: # just to chech some runs exist already
                for runlst in runs_pop:
                    k = self.runs.index(runlst)
                    self._the_runs_.pop(k)
                    self.runs.pop(k)
                self.nruns = len(self.runs)
                string = f'Removed {", ".join([r[0] for r in runs_pop])}'
        except Exception as e:
            string = '*************  W: '+str(e)
                      #012345678901234 
        return string


    def check_group(self,group):
        """
        rough check that this is a group of existing detectors
        """

        # numberHisto_int is the number of physics detectors
        # RedGreen mode has more than one period (in Isis parlance) for different stimuli ON or OFF 
        # for this purpose nexus detector counts have three indices: period, detector, bin
        # MusrRoot instead has offsets, typically [0,20,40,80] or [0,10,20,30], reflected in the label Histo No
        # whereas the list self._histo.counts() has two indices: histogram, bin, and histogram numbers are contiguous
        # e.g. on lem for numberHisto_int = 8 and offsets [0,10] indices 0,...,7 are the original histos and 8,...,15 are PPC
        numberHisto = self.numhis*self.histperiods           
        return (group>=0).all()*(group<numberHisto).all()

    def store_groups(self):
        """
        from self.groups dashboard shorthand dict to self.grouping dict alpha, lists of histogram numbers  
        """

        from mujpy.tools.tools import get_grouping
        for k,group in enumerate(self.groups):
            fgroup, bgroup, alpha = get_grouping(group['forward']), get_grouping(group['backward']), group['alpha']
            if alpha>0 and self.check_group(fgroup) and self.check_group(bgroup) and not isinstance(fgroup,str) and not isinstance(bgroup,str): # checks legal grpcalib_file
                if k==0: self.grouping=[]
                self.grouping.append({'forward':fgroup, 'backward':bgroup, 'alpha':alpha})
                # fgroup bgroup are two np.arrays of integers
            else:
                self.console('forw {}, backw {}, alpha {:.2f}, Nhisto = {}'.format(fgroup,bgroup,alpha,
                                self._the_runs_[0][0].get_numberHisto_int()))
                self.console('Groups calibration file corrupted')
                return False
        return True

              
    def promptfit(self,the_run, mprint = False, check=False):
        """
        indentifies t0 and stores self.nt0 array (all intruments) [ISIS check]

        input::

            the_run         single run instance for which t=0 is required
            ``*mprint``     True sets Minuit.print.level = 1, False 0
            ``*check``      False, saves output through self
                            True, for all subsequent instances,
                                does nothing if the_run checks with
                                    self.numhis
                                    self.nt0
                                writes to self.console and returns False 
                                if it does not

        output::

                            through self.nt0, self.dt0, self.lastbin

            t0 prompt fit method for PSI bulk musr 
                    identified by muroot2py.get_instrument() or by musr2py.readbin
            t0 bin value for PSI lem by muroot2py.get_t0_int()
            t0 edge method for ISIS (all), now broken
            t0 guess method for PSI hifi 

        WARNING: this module is temporarily for PSI only, included root
        jupyter qt mudashed, requiring a dispatcher always has self.mplot=False, command line calls can have qt 
        """

        from numpy import array, argmax, arange, zeros, zeros_like, mean, ones, sqrt, linspace, any 
        from iminuit import Minuit, cost
        import matplotlib.pyplot as P
        from mujpy.mucomponents.muprompt import muprompt
        from mujpy.mucomponents.muedge import muedge
        from mujpy.tools.tools import TauMu_mus, scan_hifi_t0_step, step
        from mujpy.tools.plot import set_fig 

        if self.mplot and not check:  # setup figure window if a plot of the prompt peak or edge fits is required

            font = {'size'   : 8}
            P.rc('font', **font)
            dpi = 100. # conventional screen dpi
            num = 0 # unique window number
            if self.datafile[-3:] == 'bin': 
                nrow, ncol = 2,3
                kwargs = {'figsize':(7.5,5),'dpi':dpi}
                title = 'Prompts t0 fit'
            elif self.datafile[-3:] =='mdu': # PSI HIFI        
                nrow, ncol = 3,3
                ###################
                #  set figure, axes (8  real counters, python number 1 2 3 4 5 6 7 8
                ###################
                # fig_counters,ax = P.subplots(3,3,figsize=(9.5,9.5),dpi=dpi)
                kwargs = {'figsize':(9.5,9.5),'dpi':dpi}
                title = 'HIFI start histo guess'
            elif self.datafile[-3:]=='nxs': # ISIS
                
                ncol = int(sqrt(self.numhis))
                nrow = -(-self.numhis//ncol) # a huge matrix
                ###################
                #  set figure, axes 
                ###################
                kwargs = {'figsize':(15,15),'layout':'tight','dpi':dpi}
                title = 'Edge t0 fit'
            fig_counters,ax = set_fig(num,nrow,ncol,title, **kwargs) # creates or recovers the figure
            #fig_counters.canvas.set_window_title(title)
        
        if self._the_instrument_  == 'LEM':
            # t0 calibration encoded in file, override only by setting self.nt0 by hand
            # self.nt0 and self.dt0 are independent of self.LEM_back_subt

            nt0 = array([int(the_run.get_t0_int(k)) for k in range(self.numhis)])
            if hasattr(self,'nt0'): 
                if any(self.nt0 < nt0 - 1) or any(self.nt0 > nt0 + 1): # to allow for small difference in rounding
                    return False
            elif not check:
                self.nt0 = nt0
                self.dt0 = zeros_like(self.nt0) # fraction of bin, ignored with tdc resolution of 195 pds  
                self.lastbin = self.nt0.min() # unused for lem
            
        elif self._the_instrument_ in ['GPS','GPD','DOLLY','FLAME','LTF','VSM']: # self.datafile[-3:] == 'bin': # PSI gps, flame, ltf, dolly, gpd
           
            ###################################################
            # fit a peak with different left and right plateaus
            ###################################################

            second_plateau = 100
            peakheight = 100000.
            peakwidth = 1.
            self.prepostpk = [50, 50]

            npeaks = []
            for counter in range(self.numhis):
                histo = array(the_run.get_histo_vector(counter,1))
                binpeak = argmax(histo)
                npeaks.append(binpeak)
            npeaks = array(npeaks)

            ###############
            # right plateau
            ###############
            nbin =  int(max(npeaks) + second_plateau) # this sets a counter dependent second plateau bin interval
            x = arange(0,nbin,dtype=int) # nbin bins from 0 to nbin-1
            self.lastbin, np3s = npeaks.min() - self.prepostpk[0], int(npeaks.max() + self.prepostpk[1])
            # final bin for background average, first bin for right plateau estimate (last is nbin)
    
            x0 = zeros(self.numhis) # for center of peaks

            #if self.mplot and not check:
            #    for counter in range(self.numhis,sum(ax.shape)):
            #        ax[divmod(counter,3)].cla()
            #        ax[divmod(counter,3)].axis('off')

            for counter in range(self.numhis):
                # prepare for muprompt fit
                histo = array(the_run.get_histo_vector(counter,1)) # 1 is binning, must be array because some loads are not
                p = [ peakheight, float(npeaks[counter]), peakwidth, 
                      mean(histo[self.firstbin:self.lastbin]), 
                      mean(histo[np3s:nbin])]
                y = histo[:nbin]
                ##############
                # guess values
                ##############
                mm = muprompt()
                mm._init_(x,y)
                mm.errordef = Minuit.LEAST_SQUARES
                m = Minuit(mm,a=p[0],x0=p[1],dx=p[2],ak1=p[3],ak2=p[4])
                # m.values = p
                m.errors = (p[0]/100,p[1]/100,0.01,p[3]/100,p[4]/100)
                m.migrad()
                A,X0,Dx,Ak1,Ak2 = m.values
                x0[counter] = X0 # store float peak bin position (fractional)  

                if self.mplot and not check:    # do plot
                    n1 = npeaks[counter]-50
                    n2 = npeaks[counter]+50
                    x3 = arange(n1,n2,1./10.)
                #ax[divmod(counter,3)].cla() cleared in set_fig
                    ax[divmod(counter,3)].plot(x[n1:n2],y[n1:n2],'.')
                    yth = mm.f(x3,A,X0,Dx,Ak1,Ak2)
                    ax[divmod(counter,3)].plot(x3,yth)
                    x_text = npeaks[counter]+10
                    nt0 = x0.round().astype(int)[counter]
                    dt0 = x0[counter] - nt0
                    ax[divmod(counter,3)].text(
                                    n1+2,
                                    0.9*max(yth),
                                    f'Det {counter+1}',
                                    color='0.3')
                    ax[divmod(counter,3)].text(
                                    x_text,
                                    0.9*max(yth),
                                    f't0={nt0}',
                                    color = 'r')
                    ax[divmod(counter,3)].text(
                                    x_text,
                                    0.82*max(yth),
                                    rf'$\delta$t0={dt0:.2f}ns')

            ##############################################################################
            # Simple cases:                                                              #
            # 1) Assume the prompt is entirely in bin nt0.                               #
            #   (python convention, the bin index is 0,...,n,...                         #
            # The content of bin nt0 will be the t=0 value for this case and dt0 = 0.    #
            # The center of bin nt0 will correspond to time t = 0,                       #
            #         time = (n-nt0 + mufit.offset + mufit.dt0)*mufit.binWidth_ns/1000.  #
            # 2) Assume the prompt is equally distributed between n and n+1.             #
            #    Then nt0 = n and dt0 = 0.5, the same formula applies                    #
            # 3) Assume the prompt is 0.45 in n and 0.55 in n+1.                         #
            #    Then nt0 = n+1 and dt0 = -0.45, the same formula applies.               #
            ##############################################################################

                # these three are the sets of parameters used by other methods
            nt0 = x0.round().astype(int) # bin of peak, nd.array of shape run.get_numberHisto_int()
            if hasattr(self,'nt0'): 
                if any(self.nt0 < nt0 - 1) or any(self.nt0 > nt0 + 1): # to allow for small difference in rounding
                    return False
            elif not check:
                self.nt0 = nt0
                self.dt0 = x0-self.nt0 # fraction of bin, nd.array of shape run.get_numberHisto_int() 
                # self.lastbin = self.nt0.min() - self.prepostpk[0] # useless: it is overwritted just before being used) 

        elif self._the_instrument_ == 'HIFI' and self._the_facility_ == 'PSI': # self.datafile[-3:] =='mdu': # PSI HIFI
            first_plateau = - 500
            second_plateau = 1500
            self.prepostpk = [70, 70]
            #############################
            # very rough guess of histo start bin
            # then 
            # fit a step
            ############################# 
            ncounters = the_run.get_numberHisto_int()
            npeaks = []
            a = 0.5*ones(ncounters)
            b = 30*ones(ncounters)
            dn = 5*ones(ncounters)
            for counter in range(ncounters):
                histo = the_run.get_histo_vector(counter,1)
                npeakguess = scan_hifi_t0_step(histo,100) # simple search for a step pattern
                if npeakguess>0:
                    npeaks.append(npeakguess)
                elif counter != 0:
                    self.console('**** WARNING: step in hifi detector {} not found'.format(counter))
                    self.console('     set to arbitrary bin 20000')
                    npeaks.append(20000)
                else:
                    npeaks.append(argmax(histo))
                ###############
                # now fit it
                ###############
                if counter != 0:
                    n2 = npeaks[counter] + second_plateau # counter dependent bin interval
                    n1 = npeaks[counter] + first_plateau
                    x = arange(n1,n2+1,dtype=int) # n2-n1+1 bins from n1 to n2 included for plotting
                    y = histo[n1:n2+1]
                    # next will try likelihood
                    c = cost.LeastSquares(x,y,1,step)
                    m = Minuit(c,a=a[counter],n=npeaks[counter],dn=dn[counter],b=b[counter])
                    # m.errors(1.,10.,1.)
                    m.migrad()
                    a[counter],n,dn[counter],b[counter] = m.values
                    if m.valid:                               
                        npeaks.pop()
                        npeaks.append(n)
                    else:
                        self.console('****   step fit not converged for detector {}'.format(counter))
            x0 = array(npeaks).astype(int)
            self.lastbin = x0.min() - self.prepostpk[0].value # final bin for background average 

            ############################
            # just show where this is and save parameters
            ############################
            if self.mplot and not check:     # do plot
                n2 = x0.max() + second_plateau # counter independent bin interval
                n1 = x0.min() + first_plateau
                for counter in range(ncounters):
                    ax[divmod(counter,3)].cla()
                    # ax[divmod(counter,3)].axis('off')
                    histo = the_runs.get_histo_vector(counter,1)
                    x = arange(n1,n2+1,dtype=int) # n2-n1+1 bins from n1 to n2 included for plotting
                    y = histo[n1:n2+1]
                    x3 = arange(n1,n2)
                    ax[divmod(counter,3)].plot(x,y,'.')
                    ax[divmod(counter3)].plot(x,
                                step(x,a[counter],npeaks[counter],dn[counter],b[counter]),'r-')
                    x_text,y_text = npeaks[counter]+10,0.8*histo.max()
                    ax[divmod(counter,3)].text(x_text,
                                  y_text,'Det #{}\nt0={}bin'.format(counter+1,x0[counter]))
            nt0 = x0
            if hasattr(self,'nt0'): 
                if any(self.nt0 < nt0 - 1) or any(self.nt0 > nt0 + 1): # to allow for small difference in rounding
                    return False
            elif not check:
                self.nt0 = nt0
                self.dt0 = zeros_like(self.nt0) # unused for hifi
                # self.lastbin = self.nt0.min() # useless: it is overwritted just before being used

        elif self._the_facility_ == 'ISIS': # self.datafile[-3:]=='nxs': # ISIS
            # warning!! counter is not defined here
            nt0, dt0 = zeros(self.numhis), zeros(self.numhis)
            if self.mplot and not check:
                for _ax in fig_counters.axes:
                    _ax.set_xticks([])
                    _ax.set_yticks([])
            for counter in range(self.numhis):
                histo = the_run.get_histo_vector(counter,1) # ,1 means no binning
                error = sqrt(histo)
                error[error == 0] = 1
                dh = histo[1:]-histo[:-1]
                kt0 = argmax(dh)
                musbin = the_run.get_binWidth_us()
                nsbin = musbin*1000
                t0 = kt0*musbin 
                N = histo[kt0+10]*TauMu_mus()
                D = 0.080
                n1 = 0
                n2 = 51
                t = musbin*linspace(n1,n2-1,n2)
                mm = muedge()
                mm._init_(t,histo[n1:n2])
                m = Minuit(mm,t00=t0,N=N,D=D)

                m.errors=(t0/100,N/100,0.8)
                m.limits=([0,None],[0,None],[0,None])
                m.print_level = 1 if mprint else 0                   
                m.migrad()
                t0,N,D = m.values
            
                nt0[counter] =  round(t0/(musbin)) # bin of peak, 
                dt0[counter] =  t0 - nt0[counter]*musbin # fraction of bin, in ns
                if self.mplot and not check:    # do plot
                    ymax = max(histo[n1:n2])
                    _ax = fig_counters.axes[counter]
                    _ax.plot(t,histo[n1:n2],'.')
                    _ax.plot(t,mm.f(t,t0,N,D))
                    x_text = t[int(0.55*n2)]
                    _ax.text(x_text,0.2*ymax,f'{nt0[counter]}',color='r')
                    _ax.text(x_text,0.1*ymax,f'{dt0[counter]:.2f}ns',color='b')
                    _ax.text(t[1]/2,0.9*ymax,f'{counter+1}',color='0.4')
            if hasattr(self,'nt0'): 
                if any(self.nt0 != nt0): 
                    return False
            elif not check:
                self.nt0 = array(nt0).astype(int)
                self.dt0 = dt0 # unused for hifi
                self.lastbin = self.nt0.min() # unised for nxs
            
        
        if not check:
            self.timebase(the_run)
            if self.mplot:    # show results                  
                P.draw()

        return True

##########################
# ASYMMETRY
##########################
    def mean_dt0(self):
        """
        Calculates average of dt0 over histograms in self.grouping       
        """

        from numpy import append, mean
        histos = append(self.grouping[0]['forward'],self.grouping[0]['backward'])
        if len(self.grouping)>1:
        # self.grouping[:]['forward'] or ['backward'] are np.arrays
            for k in range(len(self.grouping)): # find the mean of dt0 over all histos of all groups
                histos = append(histos,self.grouping[k]['forward'])
                histos = append(histos,self.grouping[k]['backward'])
                # a list of np.arrays
        return mean(self.dt0[histos])

    def timebase(self,the_run):
        """
        generates self.time::

            initializes self histoLength 
            fills self.time. 1D numpy array
            all histogram selects common time
            PSI has different t0 per histogram
            and must standardize to a common length 
        
        Time definition for center of bin n::

            time = (n - self.nt0 + self.offset + self.mean_dt0)*binWidth_ns/1000.

        1) Assume the prompt is entirely in bin self.nt0. 
            (python convention, the bin index is 0,...,n,... 
            The content of bin self.nt0 will be the t=0 value for this case and self.dt0 = 0.
            The center of bin self.nt0 will correspond to time t = 0
        2) Assume the prompt is equally distributed between n and n+1. 
            Then self.nt0 = n and self.dt0 = 0.5, the same formula applies
        3) Assume the prompt is 0.45 in n and 0.55 in n+1. 
            Then self.nt0 = n+1 and self.dt0 = -0.45, the same formula applies.

        Generates self.histoLength 
        """

        import numpy as np
   
        ##################################################################################################
        # self histoLength = self._the_runs_[0][0].get_histoLength_bin() - self.nt0.max() - self.offset 
        # needed to set a
        ##################################################################################################

        time_bins = np.arange(self.offset,the_run.get_histoLength_bin() - 
                               self.nt0.max())   # 1D np.array
        binwidth_mus = the_run.get_binWidth_ns()/1000. 
        # histoLength is the number of bins, nt0 is the t=0 bin offset is number of bins to skip 
        # say, offset = 0, nt0 = 0 (first bin in python) histoLength must coincide with get_histoLength_bin()
        self.histoLength = the_run.get_histoLength_bin() - self.nt0.max() - self.offset 

        self.time = time_bins*binwidth_mus 
        
        #if self.datafile[-3:]=='bin' or self.datafile[-3:]=='mdu': # PSI
        self.time += self.mean_dt0()*binwidth_mus # mean dt0 correction (fraction of a bin, probaby immaterial)

            
#        #                      Error eval box:
#        # Nf(t), Nb(t) are row counts from the two groupings, forward and backward
#        # Background corrected counts      y = N - b, (N = Nf,Nb  and y = yf,yb)
#        # Variance by Poisson and error propagation      ey**2 = N + b 

#        # Asymmetry as 
#        #          A = (yf - alpha*yb) / (yf +alpha*yb)
#        # error propagation has
#        #          eA = 2((yf + alpha*yb)**2 *sqrt( (yb*eyf)**2 + (yf*eyb)**2 )


    def single_for_back_counts(self,krun,kgroup):
        """
        basic method for unbinned single group single run count arrays with background subtraction

        input:: 

            krun        index of list of runs to add 
            kgroup      index of grouping, which is e.g. {'forward':[3],'backward':[4]} for 3-4 
        
        output::

            yfc, ybc, eyfc, eybc, string
                for PSI, with b_j = mean(data_j before muon arrival)
                    yfc, ybc = sum_{j in for or back} (data_j - b_j)
                    eyfc, eyfc  = sqrt(sum_{j in for or back}(data_j + b_j))
 
                for ISIS (b_j = 0)
                    yfc, ybc = sum_{j in for or back} data_j 
                    eyfc, eyfc  = sqrt(sum_{j in for or back}(data_j)
            string collects backgroung mean counts 

        Method used in mumodel and in self.asymmetry_single
        
        All output objects are 1D numpy arrays
        """

        from numpy import zeros, array, mean, sqrt

        if not self.loadfirst:
            return None, None, None, None, ''

        # 'oot' is intentional: the last three characters of '.root'.
        per_counter_t0 = self.datafile[-3:] in ('bin', 'mdu', 'oot')
        subtract_background = per_counter_t0 and not self.LEM_back_subt

        runs = self._the_runs_[krun]

        def collect_counts(counters, backgrounds):
            """Sum runs and detectors for one forward/backward group."""
            counts = zeros(self.histoLength)
            variance = zeros(self.histoLength)
            details = []
            t0_values = []

            for counter in counters:
                nc = counter + 8 if self.LEM_back_subt else counter

                t0 = self.nt0[counter] if per_counter_t0 else self.nt0[0]
                first = t0 + self.offset
                last = first + self.histoLength

                # Add raw histograms over runs before subtracting background.
                for jrun, run in enumerate(runs):
                    if jrun == 0:
                        histo = array(run.get_histo_vector(nc, 1))
                    else:
                        histo += array(run.get_histo_vector(nc, 1))

                if subtract_background:
                    back = mean(histo[self.firstbin:self.lastbin])
                else:
                    back = 0.

                signal = histo[first:last]
                counts += signal - back
                variance += signal + back
                backgrounds[counter] = back

                details.append(f'{counter + 1}: {back:.4f}')
                t0_values.append(str(self.nt0[counter]))

            t0_text = ',t0=' + ','.join(t0_values) if t0_values else ''
            message = ', '.join(details) + t0_text

            return counts, sqrt(variance), message

        yfc, eyfc, string_f = collect_counts(
            self.grouping[kgroup]['forward'],
            self.back_f[krun],
        )
        ybc, eybc, string_b = collect_counts(
            self.grouping[kgroup]['backward'],
            self.back_b[krun],
        )

        string = f' {string_f} [-] {string_b} || '

        return yfc, ybc, eyfc, eybc, string

    def single_rebinned_for_back_counts(self,krun,kgroup,tup):
        """basic method for rebinned single group single run count arrays (background corrected)

        input::

            krun        index
            kgroup      index
            tup         start, stop, pack
        
        output::
            
            yf, yb, eyf, eyb        the corresponding rebinned scounts
            string                  strings with unbinned backgrounds
        """

        from mujpy.tools.tools import rebin

        start, stop, pack = tup
        yf, yb, eyf, eyb, string = self.single_for_back_counts(krun,kgroup)
        x, yf, eyf = rebin(self.time,yf,[start,stop],pack,e=eyf) # x, rebinned time, is generated here
        _, yb, eyb = rebin(self.time,yb,[start,stop],pack,e=eyb) # time is not used
        return x, yf, yb, eyf, eyb, string

    def slice_for_back_counts(self,krun,kgroup,tup): 
        """basic methods for rebinned count array slices (background corrected)
        
        input::

            krun        index in range(len(self._the_runs_)) or -1 for [:len(self._the_runs_)]
            kgroup      index in range(len(self.groups)) or -1 for [:len(self.groups)]
            tup         range string, start, stop, pack
        
        output::

            
            yf, yb, eyf, eyb        the corresponding rebinned slices
            string                  the collected strings with backgrounds
        
        cases::

            slice==suite: A1, A21, C1, C2:  
                slice(-1,-1) [not really needed] 
            slice<suite:  A20 1d: slice(0,kgroup), 
                          B1 1d: slice(krun,0), 
                          B20 1d: slice(krun,kgroup), 
                          B21 2d: slice(krun,-1)  
        """

        from numpy import asarray

        all_runs = krun == -1
        all_groups = kgroup == -1

        run_indices = range(self.nruns) if all_runs else [krun]
        group_indices = range(len(self.groups)) if all_groups else [kgroup]

        yf_runs, yb_runs, eyf_runs, eyb_runs = [], [], [], []
        messages = []

        for jrun in run_indices:
            yf_groups, yb_groups, eyf_groups, eyb_groups = [], [], [], []
            group_messages = []

            for jgroup in group_indices:
                (
                    x,
                    yforw,
                    ybackw,
                    ey_forw,
                    ey_backw,
                    jstring,
                ) = self.single_rebinned_for_back_counts(jrun, jgroup, tup)

                yf_groups.append(yforw)
                yb_groups.append(ybackw)
                eyf_groups.append(ey_forw)
                eyb_groups.append(ey_backw)
                group_messages.append(jstring)

            yf_runs.append(yf_groups)
            yb_runs.append(yb_groups)
            eyf_runs.append(eyf_groups)
            eyb_runs.append(eyb_groups)

            message = "".join(group_messages)

            if all_runs:
                message = f"|| {self.runs[jrun]}  backgrounds " + message
            elif all_groups:
                message = "||  backgrounds " + message

            messages.append(message)

        # Arrays initially have shape (runs, groups, bins).
        # Remove only the axes corresponding to an individual selection.
        selection = (
            slice(None) if all_runs else 0,
            slice(None) if all_groups else 0,
        )

        yfr = asarray(yf_runs)[selection]
        ybr = asarray(yb_runs)[selection]
        eyfr = asarray(eyf_runs)[selection]
        eybr = asarray(eyb_runs)[selection]

        string = "\n".join(messages).removeprefix("\n")

        return x, yfr, ybr, eyfr, eybr, string

    def asymmetry_single(self,krun,kgroup,tup):
        """
        rebinned time, asymmetry and errors arrays, with grouping[kgroup]['alpha'] 

        input::

            krun        index of list containing the instance[s] of the run[s to be added]
                            musr2py/muroot2py/muisis2py  (psi or isis load routines) 
            kgroup      index of self.grouping, list of dicts, where 
                        self.grouping[kgroup]['forward'] and ['backward'] 
                            each contains a list of detector indices i
                                                ("counter 1" -> i=0)
            tup         start, stop, pack

        outputs:: 
            
                         with yf, yb, eyf, eyb = single_for_back_counts
                              _, yF, eyF = tools.rebin(t,yf,...,e=eyf)
                              x, yB, eyB = tools.rebin(t,yb,...,e=eyb)
            x            rebinned t
            asymm        asymmetry (yF-alpha*yB)/(yF+alpha*yB)
            asyme        error     2*alpha/(yF+alpha*yB)**2 * sqrt((yB*eyF)**2+(yF*eyB)**2)
                            
        x, asymm, asyme are 1 dimensional, rebinned
        """

        from numpy import exp, sqrt
        from mujpy.tools.tools import rebin

        if self.loadfirst:
            # print(the_run)
            alpha = self.grouping[kgroup]['alpha']            
            x, yf, yb, eyf, eyb, _ = self.single_rebinned_for_back_counts(krun,kgroup,tup) # _ is string containing backgrounds, unused here
            denominator = (yf + alpha*yb)
            denominator[denominator==0] = 1 # was 0.1, makes no difference 
            asymm = (yf - alpha*yb) / denominator  # 1d array
            
            #   ey_i in fcn sum_i ((y_i-y_th)/ey_i)**2 cannot be zero, but errexp can
            asyme = 2*alpha/(denominator)**2*sqrt((yb*eyf)**2+(yf*eyb)**2) # RDR
            # asyme = 2/(yb+yf)**2*sqrt((yb*eyf)**2+(yf*eyb)**2) # AS ?!?
            asyme[asyme==0] = 1 # was 1, no difference on chi2? zero yields inf chi_square 
            return x, asymm, asyme
        else:
            return None, None, None
        #############################################################
        #  ISIS)         Error evaluation, no backgrounds:          #
        #-----------------------------------------------------------#
        # PSI)          With background                             #
        # evaluate yfc, ybc, eyfc, eybc (corrected for background)  #
        #                                                           #
        #  A = [yfc - alpha ybc)]/[yfc + alpha ybc]                 #
        #  eA = 2 alpha/(yfc + alpha*ybc)**2 *                      #
        #               sqrt((ybc*eyfc)**2 + (yfc*eybc)**2)         #
        #           A. Suter calculates same with alpha=1 ?!?       #
        #############################################################
        # for ISIS the PSI formula works with zero background       #
        #############################################################

    def asymmetry_slice(self,krun,kgroup,tup):
        """
        rebinned asymmetry, with -1 index lingo, yields slice <= suite

        input::

            krun        index in range(len(self._the_runs_)) or
                            -1 for [:len(self._the_runs_)]
            kgroup      index in range(len(self.groups))
                            -1 for [:len(self.groups)]
            tup         start, stop, pack
        
        output::

            asymm       asymmetries slice, defined by index
            asyme       errors slice 
        
        cases::

            slice==suite: A1  1d: slice(0,0), 
                          A21 2d: slice(0,-1), 
                          C1  2d: slice(-1,0), 
                          C2  3d: slice(-1,-1)
            slice<suite:  A20 1d: slice(0,kgroup), 
                          B1  1d: slice(krun,0), 
                          B20 1d: slice(krun,kgroup), 
                          B21 2d: slice(krun,-1)

        used by mufitplot and mucomponents
        """

        from numpy import asarray

        all_runs = krun == -1
        all_groups = kgroup == -1

        run_indices = range(self.nruns) if all_runs else [krun]
        group_indices = range(len(self.groups)) if all_groups else [kgroup]

        asymmetry_runs = []
        error_runs = []

        for jrun in run_indices:
            asymmetry_groups = []
            error_groups = []

            for jgroup in group_indices:
                x, a, e = self.asymmetry_single(jrun, jgroup, tup)

                asymmetry_groups.append(a)
                error_groups.append(e)

            asymmetry_runs.append(asymmetry_groups)
            error_runs.append(error_groups)

        # Initially (runs, groups, bins).
        # Remove only the axes corresponding to an individual selection.
        selection = (
            slice(None) if all_runs else 0,
            slice(None) if all_groups else 0,
        )

        asymm = asarray(asymmetry_runs)[selection]
        asyme = asarray(error_runs)[selection]

        return x, asymm, asyme
     
    def single(self):
        """
        True if len(self.runs)==1

        output::

            True if there is a single run (fit type A)
            False if there are many runs (fit types B and C)
        """

        if "_the_runs_" in self.__dir__():
            return len(self._the_runs_)==1
            
    def multi_groups(self):
        """
        False if A1 or B1 or C1, True otherwise

        output::

            True if more groups (fits A2, B2, C2)
            False if just one group (fits A1, B1, C1)
        """
        return len(self.grouping)>1     
        
    def multirun(self):
        """
        True if B1, B20, B21, C1, C2, False otherwise
        """

        return len(self._the_runs_)>1

    def scan(self):
        """
        returns suite scan string, "T[K] " , "B[mT]", "Orient", "Run #   ", False if self.single()

        output::

            False if single
            'B[mT]' if it's a B scan
            'T[K] ' if it's a T scan
            '[deg]' if it's an angle scan 
            '#    ' if it's another scan
        """

        if self.single(): return False
        elif [run[0].get_temp() for run in self._the_runs_]!=[self._the_runs_[0][0].get_temp()]*len(self._the_runs_): return 'T[K] '
        elif [run[0].get_field() for run in self._the_runs_]!=[self._the_runs_[0][0].get_field()]*len(self._the_runs_): return 'B[mT]'
        elif [run[0].get_orient() for run in self._the_runs_]!=[self._the_runs_[0][0].get_orient()]*len(self._the_runs_): return 'Orientation '
        else: return 'Run # '

    def t_value_error(self,k):
        """
        deprecated? not used, not a wrong idea
        calculates T and eT values also for runs to be added::
        
            sillily, but it works also for single run
                
        ignores self.LEM_back_subt, a negligible factor for weight
        """

        from numpy import sqrt

        m = len(self._the_runs_[k]) # number of added runs
        weight = [float(sum(self._the_runs_[k][j].get_histo_vector(counter,1))) for counter in range(self._the_runs_[0][0].get_numberHisto_int()) for j in range(m)]
        if sum(weight)>0:
            weight = [w/sum(weight) for k,w in enumerate(weight)]
            t_value = sum([self._the_runs_[k][j].get_temperatures_vector()[self.thermo]
                              *weight[j] for j in range(m)])
            t_error = sqrt(sum([(self._the_runs_[k][j].get_devTemperatures_vector([self.thermo])
                              *weight[j])**2 for j in range(m)])) if self.datafile[-3:] in ['oot','bin','mdu'] else 0
        else:
            t_value, t_error = 0, 0
        return t_value, t_error


