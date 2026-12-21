class mufit(object):
    """
    fit class, creates a mumodel from a json file, executes Minuit, produces log, csv and json files

    __init__ input::

        suite instance, initiated
        dashboard_file, path and filename of json file 
    
    kwargs (defaults)::
    
        chain = True, 
            sequential best fit paramenters as input of next fit
        dash_log = None
            log to stdout, mudashed invokes mufit(...,dash_log=self.log) 
        no_fit = False, 
            dry run, for ploting guess values 
        grad = False,
            dead branch for analytical gradients
        scan = [None], 
            orders csv according to run number
            other options 'T' temperature, 'B' field, '[' orient
        verbose = False,
            if True Minuit is verbose, prints correlation matrix, etc.

    * json files are edited by mudashed.
    * mufit methods, if not otherwise specified, deal with all fits. 
    
        * method whose name includes glob or global deal with global fits

            * then the plain method deals with sequential fits

        * methods whose name ends with calib deal with alpha calibration fits

            * then the plain method name deals with fixes alpha fits 
    """

    def __init__(self,suite,dashboard_file,chain=True,dash_log=None,no_fit=False, grad=False, scan = [None], verbose = False, dashed = False, update_alphas = False):
        """
        accepts suite instance, dashboard file,*kwargs
        """

        from mujpy._version import __version__
        from mujpy.mucomponents.mucomponents import mumodel
        from mujpy.tools.tools import derange

        self.__version__ = __version__
        self.suite = suite
        self.log = dash_log if dash_log else self.suite.console # input log prevails
        self.dashed = dashed
        self.update_alphas = update_alphas
        self.nodash = True
        self.nodata = True
        self.dofit = not no_fit # initialize_only True just loads guess values, no Minuit
        self.grad = grad 
        # self scan determines the order of the csv rows: one of "Run #","Temperature","B field","Orient
        self.scan = scan  # is handled automatically if caller sets scan = the_suite.scan()[0]
        self.verbose = verbose
        self.chain = chain
        self.abort_msg = False # means no abort message

        if self._dash_load_(dashboard_file):# model syntax and data/range ok
            if not self.suite.loadfirst: # is suite loaded?
                if self.dashed:
                    self.abort_msg = ['No data in suite!','Forgot DL, run list or RL?']
                else:
                    self.log('******* No data in suite!')
                return
            else:
                self.nodata = False
                #print('mufit __init__ self.nodata {}'.format(self.nodata))
                returntup,errmsg = derange(self.dashboard["fit_range"],self.suite.histoLength-1)
                if errmsg or len(returntup)==5:
                    errmsg = f'{returntup}: 5 items not allowed in fit range' if len(returntup)==5 else errmsg 
                    if self.dashed:
                        self.abort_msg = ['No Fit: fit range error',errmsg]
                        #stop = str(int(self.suite.histoLength/1000)*1000)
                        #self.dashboard["fit_range"] = '0,'+stop+',1'
                    else:
                        self.log('********' +errmsg)
                    return
                _ , _, self.pack = returntup # self.pack used in summary
            self.lastfits = [] # lipyw_warning_dialastfit initialization: 
            self.notconverged = False
            self.dofit_(returntup) # execute fit
        else:
            return 
       
    def _dash_load_(self,dashboard_file):
        """
        try loading dashboard file
        
        input::

            dashboard_file produces a dict structure

        output::

            True/False if dashboard checks
                json syntax
                tools check_pardicts
                multigroup global has function_multi
            are passed/failed 
        """

        from mujpy.tools.tools import check_pardicts, short_path, ipyw_warning_dial #
        import json


        try: # is dashboard_file readable? 
            self.log('Reading fit guess from: '+short_path(dashboard_file,self.suite.__startuppath__))
            with open(str(dashboard_file),"r",encoding='utf-8') as f:
                self.dashboard = json.load(f)
                self.nodash = False                
        except Exception as e:
            message = (f'Log file {dashboard_file}'
                       f'Exception: {e}')
            if self.dashed:
                title = 'Json load failed'
                self.abort_msg = [title,message]
            else:
                self.log(message)
            return False

        # for command line operations of homemade dashboard (this check is already performed in mudashed)
        kc, kp, kgroup, errmsg = check_pardicts(self.dashboard,self.suite.groups) # minimal model syntax check
 
        if errmsg:

            if self.dashed:
                self.abort_msg = ['No fit: check parameters',errmsg]
            else:
                self.log(errmsg)
            return False

        return True

    def dofit_(self,returntup):
        """
        main method, invoked by _init_, a switchyard for all fit types (autodetected)

        input::

            returntup is a tuple of integers: start,stop, pack (fit range in mudashed)
        """

        from mujpy.tools.tools import int2min, int2min_global, int2_method_key, int2_global_method_key 
        from mujpy.tools.tools import version_flag, list_depth, get_title 
        from mujpy.mucomponents.mucomponents import mumodel
        from iminuit import Minuit
        from numpy import printoptions
        from matplotlib.pyplot import subplots, show
        #from matplotlib.pyplot import subplots, show

        self.the_model = mumodel()
        start, stop, pack = returntup

        #######################
        # wrappers definition #
        #######################

        A1, A20, A21, B1, B20, B21, C1, C2 = self.fit_types()
        #mr, mg = (True, True) if C2 or B20 or B21 else (True, False) if C1 or B1 else (False, True) if A20 or A21 else (False, False)
        # whether suite is multirun (mr), multigroup (mg) 
        #sr, sg = (True, True) if B20 else (True, False) if B1 or B21 else (False, True) if A20 else (False, False)
        # whether fits are run sequential (sr), group sequential (sg)

        # set the wrappers, but use them inside the if switchyard
        int2min_ = int2min_global if C1 or C2 or A21 or B21 else int2min # if A1 or B1 or A20, or B20
        int2_method_key_ = int2_global_method_key if A21 or B21 or C1 or C2 else int2_method_key # if A1, A20, B1, B20
        cost = self.the_model._chisquare_calib_ if self.calib() else self.the_model._chisquare_
        switch = 'C2' if C2 else 'A21 or B21' if A21 or B21 else 'C1' if C1 else ''
        summary = self.summary if A1 or A20 or B1 or B20 else self.summary_global # if A21 or B21 or C1 or C2  
        savefit = self.save_fit if A1 or A20 or B1 or B20 else self.save_fit_global # if A21 else        
        runs = self.suite.runs[0] if B1 or B20 or B21 else self.suite.runs # the first value for B fits
        nruns = 1 if A21 or B21 else self.suite.nruns
        self.last_summary = False
 
        # use wrappers, replicate inside if switchyard
        methods_keys = int2_method_key_(self.dashboard,self.the_model,nruns)
        if not methods_keys: # if translate, called by int2_method_keys gets an exception
            self.log('     mufit stops here')
            return
        values,errors,fixed,limits,names,pospar = int2min_(self.dashboard,runs)
        self.lastfit = Minuit(cost,
                              name=names,
                              *values)  # the only instance   
        self.lastfit.errors = errors
        self.lastfit.fixed = fixed
        first_fit = True

        def load_and_fit(krun, kgroup):
            """load and fit"""

            nonlocal first_fit

            self.the_model._load_(
                self.suite,
                methods_keys,
                krun,
                kgroup,
                self.fit_types,
                returntup,
                values,
            )

            if first_fit:
                self.ndof_(switch)
                first_fit = False

            self.execute_fit(limits, pospar)

        def update_alpha(kgroup, parameter_index):
            """update alphas from lastfit"""
            if self.calib():
                alpha = self.lastfit.values[parameter_index]
                self.suite.groups[kgroup]["alpha"] = alpha
                self.suite.grouping[kgroup]["alpha"] = alpha

        def prepare_next_fit(copy_chained=False):
            if not self.chain:
                self.lastfit.values = values
            elif copy_chained:
                self.lastfit.values = list(self.lastfit.values)

        ############################
        # scan the sequentials     #
        # B1, B20, B21, A20        #
        # and execute the singles  #
        # A1, A21, C1, C2          #
        # works also for calib     #
        ############################

        nr = self.suite.nruns
        ng = len(self.suite.groups)
        nt = nr*ng
        if B20:
            # Independent fit for every run/group pair.
            for krun in range(self.suite.nruns):
                for kgroup in range(len(self.suite.grouping)):
                    load_and_fit(krun, kgroup)

                    if self.dofit:
                        if self.update_alphas: update_alpha(kgroup, 0)
                        summary(start, stop, krun, kgroup)
                        savefit(krun, kgroup)
                        prepare_next_fit()

            # Keep your B20 log message here.

        elif B1 or B21:
            # One fit per run, optionally combining all groups.
            for krun in range(self.suite.nruns):
                load_and_fit(krun, 0 if B1 else -1)

                if self.dofit:
                    lastgroup = len(self.suite.grouping) - 1

                    for kgroup in range(len(self.suite.grouping)):
                        if self.update_alphas: update_alpha(kgroup, kgroup)
                        self.last_summary = kgroup == lastgroup
                        summary(start, stop, krun, kgroup)

                    savefit(krun, 0)
                    prepare_next_fit()

            if self.dofit: self.log(f'                                       {nr} runs x {ng} groups = {nt} best fits')

        elif A20:
            # Independent fit for each group of the single run.
            krun = 0

            for kgroup in range(len(self.suite.grouping)):
                load_and_fit(krun, kgroup)

                if self.dofit:
                    update_alpha(kgroup, 0)
                    summary(start, stop, krun, kgroup)
                    savefit(krun, kgroup)
                    prepare_next_fit(copy_chained=True)

        else:
            # One fit; summaries may cover multiple runs/groups.
            if A1:
                krun, kgroup = -1, -1
            elif A21:
                krun, kgroup = 0, -1
            elif C1:
                krun, kgroup = -1, 0
            else:  # C2/
                krun, kgroup = -1, -1

            load_and_fit(krun, kgroup)

            if self.dofit:
                last = (
                    len(self.suite.runs) - 1,
                    len(self.suite.grouping) - 1,
                )

                for krun in range(len(self.suite.runs)):
                    for kgroup in range(len(self.suite.grouping)):
                        update_alpha(kgroup, kgroup)
                        self.last_summary = (krun, kgroup) == last
                        summary(start, stop, krun, kgroup)

                savefit(0, 0)

                if (C1 or C2):
                    self.log('                                       {} runs , {} group[s], 1 best fit'.format(nr,ng))

        if not self.dofit:
            self.log('+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++')
            self.log('+     Minuit initialized with guess values and 1 fcn call       +')
            self.log('+           mufitplot will show the fit function[s]             +')
            self.log('+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++')
            self.log('')

    def execute_fit(self,limits,pospar):
        """
        Minuit execution, invoked by ``dofit_``

        input::

            limits, iminuit list of parameter limits
            pospar, True for a positive defined parameter
                e.g. Gaussian σ (maybe A)
                see also tools.int2min

        executes Minuit in self.lastfit (twice for pospars) 
        appends self.lastfit results to self.lastfits 
        """

        # print('mr is multirun {}. mg is multigroup {}'.format(mr == multirun, mg == multigroup))
        # if true mr,mg can be omitted from execute ..
        self.lastfit.limits = limits
        values = list(self.lastfit.values) # a deep copy of guess values
        if self.dofit: 
            #print('mufit execute_fit self.lastfit.values = {}'.format(self.lastfit.values))
            self.lastfit.migrad()
            if pospar: # positive defined parameters
                for k in pospar:
                    self.lastfit.limits[k] = [None,None]   
                self.lastfit.migrad()
            self.lastfit.hesse()
        else:
            self.lastfit.migrad(ncall=1) # loads and changes Minuit values in 1 iteration
            self.lastfit.values = values # restores guess values for plot
        # Minuit parameters for mufitplot (self.lastfit may change)

        def update_alpha(kgroup, parameter_index):
            """update alphas from lastfit"""
            if self.calib():
                alpha = self.lastfit.values[parameter_ind]
        values = list(self.lastfit.values) # saves a result deep copy
        self.lastfits.append(values) # stores result deep copy, hence lastfits is a list of lists

    def ndof_(self,switch):
        """
        calculates model number of degrees of freedom

        input::

            switch = 'C2' or 'A21 or B21' or 'C1'

        requires:: 

            a completed self.lastfit

        saves:: 

            self.number_dof
        """

        # required in summary and save_fit
        self.number_dof =  self.the_model._x_.size 
        #print('mufit ndof_ _x_.size {}'.format(self.the_model._x_.size))
        self.number_dof *= len(self.suite.groups) * self.suite.nruns if switch=='C2' else (
                           len(self.suite.groups)) if switch=='A21 or B21' else ( 
                           self.suite.nruns) if switch=='C1'     else 1
        self.number_dof -= self.lastfit.nfit

    def summary(self, start, stop, krun, kgroup):
        """
        logs and saves (fit, csv, cache) single asymmetry fit A1 A20 B1 B20 & their calib versions

        input::
    
            start, fit start bin
            stop, fit stop bin
            krun, index in self.suite._the_runs_
            kgroup, index in self.grouping

        output::

            saved on cache/file.log 
            printed on self.log
            saved in csv/file.csv 
            saved in fit/file.json

        invoked by ``self.dofit_`` inside a krun and/or kgroup loops
        """

        from mujpy.tools.tools import get_title, chi2std,  stringify_group, stringify_groups, version_flag
        from mujpy.tools.tools import print_components, min2int
        from io import StringIO
        from shutil import copy2
        from mujpy.tools.tools import append_log
        from mujpy.tools.tools import print_csv_components, write_csv
        from datetime import datetime
        import os

        modelname = ''.join([component["name"] for component in self.dashboard['model_guess']])
        version = self.dashboard["version"]+'_'+version_flag(self)
        the_run = self.suite._the_runs_[krun][0]
        nrun = the_run.get_runNumber_int() # = int(the_run)
        title = get_title(the_run)
        strgrps = stringify_groups(self.suite.groups) 
        strgrp = stringify_group(self.suite.groups[kgroup]) 
        chi = self.lastfit.fval /self.number_dof
        # print('mufit summary self.lastfit.fval, ndof = {},{}'.format(self.lastfit.fval,self.number_dof))
        lowchi, highchi = chi2std(self.number_dof)
        dt = (self.suite.time[1] - self.suite.time[0])*self.pack
        tup = (start,stop,self.pack)
        start, stop = self.suite.time[start]*1000, self.suite.time[stop]
        now = datetime.now()
        dt_string = now.strftime("%d/%m/%Y %H:%M:%S")  

        # logs  model+grp+run+grp+version for each individual fit (A1, A20, B1, B20)
        #     ignore if bloated, goes in cache!
        file_log = os.path.join(
                        self.suite.__cachepath__,
                        f'{modelname}.{strgrps}.{version}.log',
                        )
        nruns = 1 # dummy
        names, values, errors, shared = min2int(self.dashboard,
							                    self.lastfit,
                                                krun,
                                                kgroup,
                                                self.the_model._slice_nruns_,
                                                self.the_model._slice_ngroups_)
        ncomponents = len(names)
        nrecords = 6 + ncomponents
        # names values, errors, shared are internal values referred to mudel_guess out of a single-run-sungle-group fit
        # model csv: adds one line for each individual fit (A1, A20, B1, B20
        filename = f'{modelname}.{version}.csv' if (
                self.A20() 
                or self.A20_calib() 
                or self.B20() 
                or self.B20_calib()) else f'{modelname}.{strgrps}.{version}.csv'
        # run is in csv and for 20 fits grp is too 
        file_csv = os.path.join(
                        self.suite.__csvpath__,
                        filename,
                        )
        
        group = self.suite.groups[kgroup] # assumes only one group [at a time]
        fgroup, bgroup, alpha = (group['forward'], 
    					        group['backward'],
    					        group['alpha'])

        wa = 'a'

        if (krun, kgroup) == (0, 0) and os.path.isfile(file_log):
            copy2(file_log, file_log + '~')

        self.suite.slice_for_back_counts(-1, -1, tup)

        with StringIO() as f:
            # Keep ALL your existing f.write(...) and self.log(...)
            # statements here, starting with the underscore separator.
            # ...


            # f.write(string) # redundant? backgrounds written below, if PSI
            f.write(' '+85*'_'+'\n')
            self.log('|'+77*'-'+'|') 
            f.write(f'| Run {nrun}: {title}       group: {fgroup} - {bgroup}      offs = {self.suite.offset}  α = {alpha:.4f}   |\n')
            self.log(f'| Run {nrun}: {title}    α = {alpha:.4f}  offs = {self.suite.offset}  group: {fgroup} - {bgroup} |')

            if self.suite._the_facility_=='PSI':
                back_f = [f'{self.suite.back_f[krun,f]:.4f}' for f in self.suite.grouping[kgroup]["forward"]]
                back_b = [f'{self.suite.back_b[krun,b]:.4f}' for b in self.suite.grouping[kgroup]["backward"]]
                backs = ','.join(back_f)+' / '+','.join(back_b)
                first_f = [f'{self.suite.nt0[f] + self.suite.offset}' for f in self.suite.grouping[kgroup]["forward"]]
                first_b = [f'{self.suite.nt0[b] + self.suite.offset}' for b in self.suite.grouping[kgroup]["backward"]]
                firsts = ','.join(first_f)+' / '+','.join(first_b)
                bkg_str = f'|Background=<[{self.suite.firstbin},{self.suite.lastbin}]>: {backs} 1st bins: {firsts}'
                f.write(bkg_str+'\n')
                self.log(bkg_str)
            dt1000 = dt*1000
            f.write(f'| χᵣ² = {chi:.3f}({lowchi:.3f},{highchi:.3f}), fit on [{start:.2f}ns, {stop:.2f}µs, {dt1000:.2f}ns/bin]   @{dt_string} \n')
            self.log(f'|χᵣ² = {chi:.3f}({lowchi:.3f},{highchi:.3f}), on [{start:.2f}ns, {stop:.2f}µs] {dt1000:.2f}ns/bin @{dt_string}|')
            f.write('|'+85*'-'+'|\n') 
            self.log('|'+77*'-'+'|')
            maxlen = 0
            par_err_str = ''
            for name,value,error,share in zip(names,values,errors,shared):
                f.write('| '+print_components(name, value, error, share)+'\n')
                self.log('| '+print_components(name, value, error, share))
                par_err_str += print_csv_components(value,error)
            # zip_forw, zip_backw = zip(names,values,errors,shared), zip(reversed(names),reversed(values),reversed(errors),reversed(shared))
            # zip_nam_val_err = zip_forw if self.suite.console_method=='print' else zip_backw
            # for name,value,error,share in zip(names,values,errors,shared):
            #     self.log('| '+print_components(name, value, error, share))
            f.write('|'+85*'-'+'|\n')
            self.log('|'+77*'_'+'|')
            # Add this after the final f.write/self.log,
            # still inside the "with" block:
            append_log(
                file_log, f.getvalue(), nrun, fgroup, bgroup, wa
            )
            self.if_not_converged(f)

        filespec = self.suite.datafile[-3:]
        header, row = self.prepare_csv_row(par_err_str,krun=krun,kgroup=kgroup) 
        string1, string2 = write_csv(header,row,the_run,file_csv,filespec,scan=self.scan)
        self.log(string2)
        return

    def summary_global(self,start,stop,krun,kgroup):
        """
        logs and saves (fit, csv, cache) global asymmetries fits A21 B21 C1 C2 & their calib versions

        input::

            start, stop, fit start and stop bins
            krun, index in self.suite._the_runs_
            kgroup, index in self.grouping

        called::

            A21: ngroup times, C1: nrun times, B21 and C2: nrun*ngroup times 
            shows extracted single fit, single group results in self.log
                ln model format
            adds  each to a unique cache/file.log
            adds a row for each to a unique csv/file.csv
            if (krun,kgroup)==(0,0) 
                C1,C2     saves a unique Minuit parameters cache/U_file.log
                A21, B21  adds a Minuit parameters row to a unique csv/U_file.csv
                          in global parameter format
        """

        from mujpy.tools.tools import get_title, chi2std, stringify_groups, version_flag
        from mujpy.tools.tools import print_components
        from mujpy.tools.tools import min2int_global
        from mujpy.tools.tools import value_error, chunk
        from mujpy.tools.tools import print_csv_components, write_csv
        from io import StringIO
        from contextlib import nullcontext
        from shutil import copy2
        from mujpy.tools.tools import append_global_log
        from datetime import datetime
        import os

        #   print('mufit summary_global krun, kgroup {} {}'.format(krun, kgroup))
        _,_,A21,_,_,B21,C1,C2 = self.fit_types()
        modelname = ''.join([component["name"] for component in self.dashboard['model_guess']])
        version = self.dashboard["version"]+'_'+version_flag(self)
        the_run = self.suite._the_runs_[krun][0] # this is an instance 
        title = get_title(the_run)
        nrun = the_run.get_runNumber_int()
        #print('mufit summary_global nrun {}'.format(nrun))a # this nrun is correc
        strgrp = stringify_groups(self.suite.groups) if C1 else stringify_groups(self.suite.groups,joinch='+') 
        chi = self.lastfit.fval/self.number_dof 
        lowchi, highchi = chi2std(self.number_dof)
        dt = (self.suite.time[1] - self.suite.time[0])*self.pack
        tup = (start,stop,self.pack)
        start, stop = self.suite.time[start]*1000, self.suite.time[stop]
        now = datetime.now()
        dt_string = now.strftime("%d/%m/%Y %H:%M:%S")  

        #   bloated, but goes to csv
        # strg = strgrp+'.' if C1 else ''
        file_log = os.path.join(
                    self.suite.__cachepath__,
                    f'{modelname}.{strgrp}.{version}.log',
                    )
        file_csv = os.path.join(
                    self.suite.__csvpath__,
                    f'{modelname}.{version}.csv',
                    )

        # Run index within the current fit, rather than the whole suite.
        fit_krun = 0 if A21 or B21 else krun

        cnames, cvalues, cstds, cnonhash = min2int_global(
            self.dashboard,
            self.lastfit.values,
            self.lastfit.errors,
            fit_krun,
            kgroup,
            self.the_model._slice_nruns_,
            self.the_model._slice_ngroups_,
        )
        # names values, errors, honhash are model_guess internal ones obtained by a global fit
        filespec = self.suite.datafile[-3:]
        string2 = []
 
# list (groups) of lists (omponents) of lists (parameters)
        sumlength = 100
        first_summary = (
            (krun, kgroup) == (0, 0)
            or (B21 and kgroup == 0)
        )

        if A21 or B21:
            if first_summary:
                # Back up the shared file once before this fit sequence.
                if (krun, kgroup) == (0, 0) and os.path.isfile(file_log):
                    copy2(file_log, file_log + '~')

                self._global_log_buffer = StringIO()

            # Keep the buffer open between group-summary calls.
            log_context = nullcontext(self._global_log_buffer)

        else:  # C1/C2: retain whole-fit replacement.
            wa = 'w' if first_summary else 'a'

            if first_summary and os.path.isfile(file_log):
                os.replace(file_log, file_log + '~')

            log_context = open(file_log, wa, encoding='utf-8')

        self.suite.slice_for_back_counts(-1, -1, tup)
        dt1000 = dt * 1000

        with log_context as f:
            if first_summary:
                # Existing header and global-parameter writing...  
                # write Run chi2 header in log
                #f.write(string)
                f.write(' '+96*'_'+'\n')
                nch = sumlength - 2
                self.log(' '+nch*'_')
                if A21 or B21: 
                    string = '| Run {}: {}    Global fit of {}'.format(nrun,title,dt_string)
                    f.write(string+21*' '+'|\n')
                    self.log(string+24*' '+'|')
                    if self.suite._the_facility_=='PSI':
                        back_f = [f'{self.suite.back_f[krun,f]:.4f}' for f in self.suite.grouping[kgroup]["forward"]]
                        back_b = [f'{self.suite.back_b[krun,b]:.4f}' for b in self.suite.grouping[kgroup]["backward"]]
                        backs = ','.join(back_f)+' / '+','.join(back_b)
                        first_f = [f'{self.suite.nt0[f] + self.suite.offset}' for f in self.suite.grouping[kgroup]["forward"]]
                        first_b = [f'{self.suite.nt0[b] + self.suite.offset}' for b in self.suite.grouping[kgroup]["backward"]]
                        firsts = ','.join(first_f)+' / '+','.join(first_b)
                        bkg_str = f'| Background=<[{self.suite.firstbin},{self.suite.lastbin}]>: {backs} 1st bins: {firsts}'
                        f.write(bkg_str+'\n')
                        self.log(bkg_str)

                    string = f'| χᵣ² = {chi:.3f}({lowchi:.3f},{highchi:.3f}) ,    on [{start:.2f}ns, {stop:.2}µs, {dt1000:.2f}ns/bin]'
                    f.write(string+33*' '+'|\n')
                else:
                    string = f'| Global fit χᵣ² = {chi:.3f} ({lowchi:.3f},{highchi:.3f}) ,    on [{start:.2f}ns, {stop:.2}µs, {dt1000:.2f}ns/bin]'
                    f.write(string+21*' '+'|\n')
                nch = sumlength - 2 - len(string) if sumlength-len(string) - 1 >=0 else sumlength - 1
                self.log(string+nch*' '+'|')
                string= '|'
                if all([cn for component in cnonhash for cn in component]): # A21 and B21
                    n, v, e = [pardict['name'] for pardict in self.dashboard['globpardicts_guess']], self.lastfit.values, self.lastfit.errors
                    for nam, val, err in zip(n,v,e):
                        string += ' '+nam+'='+value_error(val,err)
                    f.write(string+'\n')
                    self.log(string)
                    # add row[s] to a global csv/'U'+file_csv
                    #if wa=='w' and (A21 or B21):
                    # write unique Minuit
                    csv_format = '{:.4f}'
                    csv_large = '{:.4e}'
                    large = 8
                    minstr = [csv_format.format(par) if len(csv_format.format(par))<= large  else (
                              csv_large.format(par)) for par in self.lastfit.values] # minuit values in {:.4f}/{:.4e} format
                    eminstr = [csv_format.format(std) if len(csv_format.format(par))<= large else (
                               csv_large.format(std)) for par,std in zip(self.lastfit.values,self.lastfit.errors)] # minuit stds in {:.4f}/{:.4e} format
                    par_err_str = ','.join([x for xs in zip(minstr,eminstr) for x in xs])+',' 
                    n = [pardict['name'] for pardict in self.dashboard['globpardicts_guess']] # just plain globpardicts names
                    # reconstruct run replicas

                    file = self.suite.__csvpath__+'U_'+modelname+'.'+version+'.csv'
                    header, row = self.prepare_globcsv_row(n,par_err_str,krun)
                    string1, string0 = write_csv(header,row,the_run,file,filespec,scan=self.scan) 
                    self.log(string0)
                else: # C1 and C2
                    # a sinle log file with une line run
                    start = len(self.dashboard['globpardicts_guess'])
                    nhash = len([k for k,pardir in enumerate(self.dashboard['globpardicts_guess']) if pardir['flag']=='#'])
                    globnames = [self.lastfit.params[i].name for i in range(self.lastfit.npar)]
                    n, v, e  = globnames[:start], self.lastfit.values[:start], self.lastfit.errors[:start]
                    strun = str(nrun)
                    for nam, val, err in zip(n,v,e):
                        if strun in nam:
                            f.write(string+'\n')
                            self.log(string)
                            string= '|'+20*' '
                            strun = 'strun'
                        string += ' '+nam+'='+value_error(val,err)
                    f.write(string+'\n')
                    self.log(string)
                    n, v, e  = globnames[start:], self.lastfit.values[start:], self.lastfit.errors[start:]
                    for nam, val, err in zip(chunk(n,nhash),chunk(v,nhash),chunk(e,nhash)):
                        string = '|'+20*' '
                        for na,va,er in zip(nam,val,err):
                            string += ' '+na+'='+value_error(va,er)
                        f.write(string+'\n')
                        self.log(string)
###################################################################
# this is a single krun, single kgroup global summary             #
#           each:                printed on self.log              #
#                                saved in csv/file.csv rows       #
#           krun,kgroup=(0,0)#   saved in a single cache/file.log #
#                                saved in a single  fit/file.json #
###################################################################
            runs = self.suite.runs[krun] 
            # names is list of lists of lists of lists of parameters
            # for krn,runadd in enumerate(runs): # A21, B21 no loop  
#                for g1,n1,v1,e1 in zip(self.suite.groups[::2],names[::2],values[::2],errors[::2]),
#                                               self.suite.groups[1::2],names[1::2],values[1::2],errors[1::2]):
            g = self.suite.groups[kgroup]
            fg,bg,al = g['forward'], g['backward'], g['alpha'] 
            string = ' on group: {} - {}   α = {:.3f}   |'.format(fg,bg,al)
            nch = sumlength - 1 - len(string) if sumlength-len(string) - 1 >=0 else sumlength - 1
            if not (self.C2_calib()): 
                f.write('|'+(nch-3)*'-'+string+'\n')
                self.log('|'+nch*'-'+string)
            par_err_str = ''
            for kc,(n,v,e,nh) in enumerate(zip(cnames,cvalues,cstds,cnonhash)): # names, ... model_guess [component[parameter]] for krun, kgroup
                #print('mufit summary_global len(n) len(nh) {} {}'.format(len(n),len(nh))) 
                if not (self.C2_calib() and kc==0):
                    f.write('| '+print_components(n, v, e, nh,global_fit=True)+'\n')
                    self.log('| '+print_components(n, v, e, nh, global_fit=True))
                else:
                    f.write('| '+print_components(n, v, e, nh,global_fit=True)+3*' '+(nch-26)*'-'+string+'\n')
                    self.log('| '+print_components(n, v, e, nh, global_fit=True)+3*' '+(nch-22)*'-'+string)
                par_err_str += print_csv_components(v,e)
            nch = sumlength - 2
            header, row = self.prepare_csv_row(par_err_str,krun=krun,kgroup=kgroup) 
            string1, string_out = write_csv(header,row,the_run,file_csv,filespec,scan=self.scan)
            run='+'.join(self.suite.runs[krun])
            get_value = the_run.get_temp() if (
                            self.scan[0] == 'T') else the_run.get_field() if (
                            self.scan[0] == 'B') else the_run.get_orient() if (
                            self.scan[0] == 'O') else ' run'
            scan = 'scan ' if self.scan == [None] else self.scan 
            string = '|    Run '+run+': '+scan+'='+get_value
            # f.write(string+'\n')
            self.log(string+'  '+string_out)
            if self.last_summary:
                f.write('|' + (nch - 4) * '_' + '|\n')
                self.log('|' + nch * '_' + '|')
                self.if_not_converged(f)

                if A21 or B21:
                    append_global_log(
                        file_log,
                        f.getvalue(),
                        nrun,
                    )
                    f.close()

        if self.last_summary and (C1 or C2):
            file_csv_global = self.write_global_user_csv(
                modelname, version
            )
            self.log(f'Minuit parameters written to {file_csv_global}')

        return 

    def if_not_converged(self,f):
        """
        logs warnings if Minuit did not converge 
        """

        if not self.lastfit.valid:
            self.log('')
            self.log(27*'*'+' Minuit did not converge! '+27*'*')
            self.log('')
            f.write('')
            f.write(27*'*'+' Minuit did not converge! '+27*'*')
            f.write('')
            self.notconverged = True
        # how many groups?
        if self.verbose and not self.lastfit.valid:
            strout = str(self.lastfit).split('\n')
            for k in range(len(strout)):
                self.log(strout[k])
    
    def save_fit(self,krun,kgroup):
        """
        saves individual results in a fit/file_ft.json files, ft = 'A1','A20','B1' or 'B21'  

        input::

            krun, index in self.suite._the_runs_
            kgroup, index in self.suite.groups

        saves:: 

            guess dashboard file dict adding the bestfit parameters as "model_result"
            filename is __cachepath__ + modelname + nrun  + strgrp + version .json
                nrun = runNumber, strgrp = shorthand for group
                version += 'A1' or 'A20' or 'B1' or 'B20'
        """

        from mujpy.tools.tools import min2int, version_flag
        import json
        import os
        from copy import deepcopy
                
        version = self.dashboard["version"]+'_'+version_flag(self)
        group = self.suite.groups[kgroup] # assumes only one group
        fgroup, bgroup, alpha = group['forward'],\
				                group['backward'],\
				                group['alpha']
        strgrp = fgroup.replace(',','_')+'-'+bgroup.replace(',','_')
        modelname = ''.join([component["name"] for component in self.dashboard['model_guess']])
        the_run = self.suite._the_runs_[krun][0]
        nrun = str(the_run.get_runNumber_int())
        file_json = self.suite.__fitpath__+modelname+'.'+nrun+'.'+strgrp+'.'+version+'.json'

        # replace (guess) values with Minuit.values, leave error as step, add fit_range, std and chi2
        # do not replace names, they are autogenerated by mufit
        names, values, errors,_ = min2int(self.dashboard,
                                          self.lastfit,
                                          krun,
                                          kgroup,
                                          self.the_model._slice_nruns_,
                                          self.the_model._slice_ngroups_)
        # print(self.dashboard["model_guess"])
        self.dashboard["model_result"] = deepcopy(self.dashboard["model_guess"])
        for k,component in enumerate(self.dashboard["model_result"]):
            value, std = values[k], errors[k]
            for j,pardict in enumerate(component['pardicts']):
                pardict["value"] = value[j]
                pardict["std"] = std[j]
        self.dashboard["chi2"] = self.lastfit.fval /self.number_dof
        self.dashboard["grp_calib"] = self.suite.groups
        if os.path.isfile(file_json): 
            os.rename(file_json,file_json+'~')
        with open(str(file_json),"w",encoding='utf-8') as f:
            json.dump(self.dashboard,f, indent=2,ensure_ascii=False) # ,object_pairs_hook=OrderedDict)
        short_json = file_json.replace(self.suite.__startuppath__,'.')              
        self.log('{}  saved.  '.format(short_json))

    def save_fit_global(self,krun,kgroup):
        """
        saves global fit results in a fit/file._ft.json file, ft = 'A21','B21','C1' or 'C2'

        input::

            krun, index in self.suite._the_runs_
            kgroup, dummy for compatibility with save_fit

        saves:: 

            guess dashboard json adding bestfit parameters as "globpardicts_result"
            filename is __cachepath__ + modelname + nrun  + srtgrp0 + strgrp...  + version .json
                version +=  'A21','B21','C1' or 'C2'
                nrun = runNumber, strgrp0,1,... = shorthand for all groups
        """

        from mujpy.tools.tools import stringify_groups, version_flag, min2int_global
        import json
        import os
        from copy import deepcopy
        
        # file name composition        
        version = self.dashboard["version"]+'_'+version_flag(self)
        strgrp = stringify_groups(self.suite.groups)
        modelname = ''.join([component["name"] for component in self.dashboard['model_guess']])
        the_run = self.suite._the_runs_[krun][0]
        nrun = str(the_run.get_runNumber_int())
        file_json = self.suite.__fitpath__+modelname+'.'+nrun+'.'+strgrp+'.'+version+'.json'
        self.dashboard["model_result"] = deepcopy(self.dashboard["model_guess"])
        self.dashboard["globpardicts_result"] = deepcopy(self.dashboard["globpardicts_guess"])
        _, _, _, nonhash = min2int_global(self.dashboard,self.lastfit.values,self.lastfit.errors,
                                          krun,kgroup,self.the_model._slice_nruns_,self.the_model._slice_ngroups_) # comp list of par lists
        chi2 = []
#        names = [parameter["name"] for parameter in self.dashboard["globpardicts_guess"]]
        if all([nh for nhc in nonhash for nh in nhc]): # no hash parameters A21 or B21, all minuit parameters are globpars
            #print('mufit save_fit_global nonhash {}'.format(nonhash))
            j = -1
            for value,std in zip(self.lastfit.values,self.lastfit.errors):
                j += 1
                self.dashboard["globpardicts_result"][j]['value'] = value
                self.dashboard["globpardicts_result"][j]['std'] = std
        else:  # C1 or C2, save globpars and define rest as hash_results
            for j,pardict in enumerate(self.dashboard['globpardicts_result']):
                pardict['value'] = self.lastfit.values[j]
                pardict['std'] = self.lastfit.errors[j]
            start = len(self.dashboard['globpardicts_result'])
            self.dashboard['hash_result'] = []
            names = [self.lastfit.params[i].name for i in range(start,self.lastfit.npar)]
            for name,value,std in zip(names,self.lastfit.values[start:],self.lastfit.errors[start:]):
                self.dashboard['hash_result'].append({'name':name,'value':value,'std':std})
# must add here also the "model_guess" with values replaced by fit results.
# for multigroup_globpardicts these are the model 
        self.dashboard["chi2"] = self.lastfit.fval /self.number_dof
        if os.path.isfile(file_json): 
            os.rename(file_json,file_json+'~')
        with open(str(file_json),"w",encoding='utf-8') as f:
            json.dump(self.dashboard,f, indent=2,ensure_ascii=False)
        string = '{} saved'.format(file_json)
        self.log(string)

    def prepare_csv_row(self,par_err_str,krun = 0,kgroup=0):
        """
        writes header row, single model row, for all fit types

        input::

            par_err_str text string containing csv of parameter values, std 
            krun, index in self.suite._the_runs_[krun][0]
            kgroup, index in  self.suite.groups[kgroup]

        output::

            header, model-specific csv header 
                    to compare with csv file
            row, line to be added to the csv file

        prepares a csv-like row (#, Tsample, B, O [,group], best fit parameters)
        to be imported for figures
        """

        from mujpy.tools.tools import chi2std, init_csv_row, stringify_group #, get_title, spec_prec
        from mujpy.tools.tools import chi2_csv, min2int_names
        
        filespec = self.suite.datafile[-3:]
        lowchi, hichi = chi2std(self.number_dof)

        the_run = self.suite._the_runs_[krun][0]
        group = self.suite.groups[kgroup] # assumes only one group
        fgroup, bgroup, alpha = group['forward'],\
                                group['backward'],\
                                group['alpha']
        row = init_csv_row(filespec, the_run, group=stringify_group(group)) # run T B valid for all fits
        # group is always included in the csv
        model =  self.dashboard["model_guess"]
        chi = self.lastfit.fval/self.number_dof # true fit reduced chi square, fval is cost (chi2) at the minimum
        row += par_err_str 
        row += chi2_csv(chi,lowchi,hichi,alpha,self.suite.offset)
        row += '\n'
        # row is formatted with appropriate rounding, write directly
        # self.console(row)
        if filespec == 'bin' or filespec == 'mdu' or filespec == 'root':
            header = ['#0.Run','1.T_cryo[K]','2.e_T_cryo[K]','3.B[G]','4.Orient','5.group']
            k = 5
        else: # ISIS NeXus
            header = ['#0.Run','1.T[K]','2.B[G]','3.Orient','4.group']
            k = 4
        # now model parameter names for header
        nruns = 1
        names = min2int_names(self.dashboard)
        # works for all fits to produce model component list of parameter names lists
        for parnames in names: 
            for parname in parnames:
                k += 1
                header.append(str(k)+'.'+parname)
                k += 1
                header.append(str(k)+'.'+'e_'+parname)
        k += 1
        header.append(str(k)+'.'+'chi2_r')
        k +=1
        header.append(str(k)+'.'+'chi2_low')
        k += 1
        header.append(str(k)+'.'+'chi2_hi')
#        if self.suite.multi_groups():
#            for jgroup,group in enumerate(self.suite.groups):
#                header.append('alpha{}'.format(jgroup))
#        else:
        k += 1
        header.append(str(k)+'.'+'alpha')
        k += 1
        header.append(str(k)+'.'+'offset_bin')
        header.append('timestring\n')
        return ','.join(header), row

    def prepare_globcsv_row(self,names,par_err_str,krun,include_chi2=True):
        """
        writes header row, Minuit paramenter row for B21, A21 fits

        input::

            par_err_str text string containing csv of Minuit parameter values, std 
            krun index in run list
        
        output::

            header, a globpar-specific csv header 
                    with a run and a group column
            row, the line to be added to the csv file

        prepares a csv-like row of best fit parameters 
        that can be imported to produce figures
        """

        from mujpy.tools.tools import chi2std, init_csv_row, stringify_group #, get_title, spec_prec
        from mujpy.tools.tools import chi2_csv, min2int_names
        #from mujpy.tools.tools import min2_csv, min2_global_csv #, list_depth

        
        # A1, A20, A21, B1, B20, B21, C1, C2 = self.fit_types()
        filespec = self.suite.datafile[-3:]
        lowchi, hichi = chi2std(self.number_dof)
        the_run = self.suite._the_runs_[krun][0]
        row = init_csv_row(filespec, the_run) # run T B valid for all fits, group = False default 
        # group is always included in the csv
        #model =  self.dashboard["model_guess"]
        if self.calib():
            alpha = 1.00
        else:
            alpha = [group['alpha'] for group in self.suite.groups]
        chi = self.lastfit.fval/self.number_dof # true fit reduced chi square, fval is cost (chi2) at the minimum
        row += par_err_str 
        chi_fields = chi2_csv(
                    chi, lowchi, hichi, alpha, self.suite.offset
                    ).split(',')

        if not include_chi2:
            chi_fields[:3] = ['', '', '']

        row += ','.join(chi_fields)
        # row += chi2_csv(chi,lowchi,hichi,alpha,self.suite.offset) # now accepts also lists of alphas
        row += '\n'
        # row is formatted with appropriate rounding, write directly
        # self.console(row)
        #if filespec == 'bin' or filespec == 'mdu' or filespec == 'root':
        #   header = ['#0.Run','1.T_cryo[K]','2.e_T_cryo[K]','3.B[G]']
        #    k = 3
        #else: # ISIS NeXus
        header = ['#0.Run','1.T[K]','2.eT[K]','3.B[G]','4.Orient']
        k = 4
        # now model parameter names for header
        # works for all fits to produce model component list of parameter names lists
        for name in names:
            k += 1
            header.append(str(k)+' '+name)
            k += 1
            header.append(str(k)+' '+'e_'+name)
        k += 1
        header.append(str(k)+' '+'chi2_r')
        k +=1
        header.append(str(k)+' '+'chi2_low')
        k += 1
        header.append(str(k)+' '+'chi2_hi')
#        if self.suite.multi_groups():
#            for jgroup,group in enumerate(self.suite.groups):
#                header.append('alpha{}'.format(jgroup))
#        else:
        if self.calib():
            k += 1
            header.append(str(k)+' '+'alpha')
        else:
            for a in alpha:
                k += 1
                header.append(str(k)+' '+'alpha')
        k += 1
        header.append(str(k)+' '+'offset_bin')
        header.append('timestring\n')
        return ','.join(header), row

    def write_global_user_csv(self, modelname, version):
        """Write C1/C2 Minuit parameters, one row per run."""
        from pathlib import Path
        from mujpy.tools.tools import print_csv_components

        pardicts = self.dashboard['globpardicts_guess']
        names = [pardict['name'] for pardict in pardicts]

        local_indices = [
            index
            for index, pardict in enumerate(pardicts)
            if pardict['flag'] == '#'
        ]
        local_offsets = {
            index: offset
            for offset, index in enumerate(local_indices)
        }

        nbase = len(pardicts)
        nlocal = len(local_indices)

        values = list(self.lastfit.values)
        errors = list(self.lastfit.errors)

        expected = nbase + (self.suite.nruns - 1) * nlocal
        if len(values) != expected:
            raise ValueError(
                f'Expected {expected} Minuit parameters, '
                f'found {len(values)}'
            )

        rows = []

        for krun in range(self.suite.nruns):
            parts = []

            for index, pardict in enumerate(pardicts):
                local = pardict['flag'] == '#'

                # Shared/fixed parameters appear only in the first row.
                if not local and krun > 0:
                    parts.append(',,')
                    continue

                fit_index = index

                if local and krun > 0:
                    fit_index = (
                        nbase
                        + (krun - 1) * nlocal
                        + local_offsets[index]
                    )

                parts.append(
                    print_csv_components(
                        [values[fit_index]],
                        [errors[fit_index]],
                    )
                )

            header, row = self.prepare_globcsv_row(
                names,
                ''.join(parts),
                krun,
                include_chi2=(krun == 0),
            )
            rows.append(row)

        path = Path(self.suite.__csvpath__) / (
            f'U_{modelname}.{version}.csv'
        )

        if path.exists():
            path.replace(str(path) + '~')

        path.write_text(
            header + ''.join(rows),
            encoding='utf-8',
        )

        return str(path)

    def calib(self):
        """
        True if first model component is 'al'
        """
        
        return self.dashboard['model_guess'][0]['name']=='al'

    def globpar(self): # this is a global fit using globpardicts
        """
        True if global fit A21, B21, C1, C2

        self.globpar() synonym of self.global_fit() 
        """
        return "globpardicts_guess" in self.dashboard.keys()

    def hash_in_component(self): # this dashboard has minuit parameters in the model components
        """
        True for C1 and C2 fits

        identifies global fits with 'flag':'#' in 'globpardicts_guess',
        which generate a local, labelled Minuit parameter replica for each run in the suite 
        """

        # empty list, no ~ flags, is equivalent to False, non empty list is True
        return any([pardict['flag']=='#' for pardict in self.dashboard["globpardicts_guess"]])

    def A1(self): # single run singlegroup 
        """
        True for A1 fit
        """
        return self.suite.single() and not (self.calib() or self.suite.multi_groups() or self.globpar())
            
    def A1_calib(self): # single run calib singlegroup 
        """
        True for A1 calib fit
        """

        return self.suite.single() and self.calib() and not (self.suite.multi_groups() or self.globpar())
            
    def A20(self): # single run multigroup sequential 
        """
        True for A20 fit
        """

        return self.suite.single() and self.suite.multi_groups() and not self.globpar() and not self.calib()

    def A20_calib(self): # single run calib multigroup sequential 
        """
        True for A20 calib fit
        """

        return self.suite.single() and self.suite.multi_groups() and not self.globpar() and self.calib()
                
    def A21(self): # single run multigroup global 
        """
        True for A21 fit
        """

        return self.suite.single() and self.suite.multi_groups() and self.globpar() and not self.calib()
                
    def A21_calib(self): # single run calib multigroup global 
        """
        True for A21 calib fit
        """

        return self.suite.single() and self.suite.multi_groups() and self.globpar() and self.calib()
                
    def B1(self): # multirun sequential singlegroup 
        """
        True for B2 fit
        """

        return not (self.suite.single() or self.suite.multi_groups() or self.globpar() or self.calib())

    def B1_calib(self): # multirun sequential singlegroup 
        """
        True for B1 calib fit
        """

        return not (self.suite.single() or self.suite.multi_groups() or self.globpar()) and self.calib()

    def B20(self): # multirun sequential multigroup global
        """
        True for B20 fit
        """

        return self.suite.multi_groups() and not (self.suite.single() or self.globpar() or self.calib())

    def B20_calib(self):
        """
        True for B20 calib fit
        """

        return self.suite.multi_groups() and not (self.suite.single() or self.globpar()) and self.calib()

    def B21(self): # multirun sequential multigroup global
        """
        True for B21 fit
        """

        return self.suite.multi_groups() and self.globpar() and not self.suite.single() and not self.hash_in_component() and not self.calib()

    def B21_calib(self):
        """
        True for B21 calib fit
        """

        return self.suite.multi_groups() and self.globpar() and not self.suite.single() and not self.hash_in_component() and self.calib()

    def C1(self): # multirun global singlegroup
        """
        True for C1 fit
        """
        return not self.suite.multi_groups() and not self.suite.single() and self.globpar() and self.hash_in_component() and not self.calib()

    def C1_calib(self): # multirun global singlegroup
        """
        True for C1 calib fit
        """

        return not self.suite.multi_groups() and not self.suite.single() and self.globpar() and self.hash_in_component() and self.calib()

    def C2(self): # multirun global multigroup global
        """
        True for C2 fit
        """

        return self.suite.multi_groups() and not self.suite.single() and self.globpar() and self.hash_in_component() and not self.calib()

    def C2_calib(self): # multirun global multigroup global
        """
        True for C2 calib fit
        """

        return self.suite.multi_groups() and not self.suite.single() and self.globpar() and self.hash_in_component() and self.calib()

    def check_fit(self):
        """
        check that fit verifications are mutually exclusive
        """

        def single_true(iterable):
            i = iter(iterable)
            return any(i) and not any(i)

        return single_true([self.A1(), self.A1_calib(),
                            self.A20(), self.A20_calib(), 
                            self.A21(), self.A21_calib(), 
                            self.B20(), self.B20_calib(),
                            self.B21(), self.B21_calib(),
                            self.C1(), self.C1_calib(),
                            self.C2(), self.C2_calib()])
               
    def fit_types(self):
        """
        list all A1, ... , C2 booleans, in order

        Xyz is True for Xyz or Xyz_calib
        """

        A1 = self.A1() or self.A1_calib()
        A20 = self.A20() or self.A20_calib()
        A21 = self.A21() or self.A21_calib()
        B1 = self.B1() or self.B1_calib()
        B20 = self.B20() or self.B20_calib()
        B21 = self.B21() or self.B21_calib()
        C1 = self.C1() or self.C1_calib()
        C2 = self.C2() or self.C2_calib()
        return A1, A20, A21, B1, B20, B21, C1, C2

    def global_fit(self):
        """
        True for global fits

        True for global fits A21,B21, C1, C2 & calib 
        False for plain fits A1, A20, B1, B20 & calib
        """

        return "globpardicts_guess" in self.dashboard.keys()

