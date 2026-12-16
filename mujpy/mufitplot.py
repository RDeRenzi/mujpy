class mufitplot(object):
    """
    A mujpy plot class for fit guess/results and fft the residues

    input::

        plot_range: 2 to 5 values
            start, stop
            start, stop, pack for rebinned data
            start, stopearly, packearly, stop, packlate
                the early range and the late range have distinct packs
        the_fit: the mufit instance, invoked before calling mufitplot

    ``**kwargs`` = default::

        guess = False, results are plotted, True, starting guess plot
        rotating_frame_frequencyMHZ = 0 -> no transform, float -> transform
        fft_range = 1 or 3 values,
            None, default, no fft
            start, stop, sigma (LB, in MHz aliasing exponential filter)  
            real = True, rephased fft amplitude, False power
            fig_fit = None, a handle to recycle the fig
            fig_fft = None, same
            plot_out = None, an Output widget for ipympl plots

    produces::

        the single asymmetry fit A1 
            a static plot
        multiple asymmetries, fit A20, A21, B1, B20, B21, C1, C2
            animations, 1s/frame, stop/anim toggle

    fig handle is now handled automatically 
    """

    def __init__(self,plot_range,the_fit,
                 guess=False,
                 rotating_frame_frequencyMHz = 0.0,
                 fft_range = None,
                 real=True,
                 fig_fit=None,
                 fig_fft=None,
                 plot_out=None):
        """
        __init__  for the class
        """

#        from mujpy.mucomponents.mucomponents import mumodel
        
# reassigned, for backward compatibility  
        from mujpy._version import __version__
        from mujpy.tools.tools import derange
        self.__version__ = __version__
        self.plot_out = plot_out
        self.dashed = the_fit.dashed
        self.warn_msg = False
        self.fit_types = the_fit.fit_types
        self.calib = the_fit.calib()
        self.global_fit = the_fit.global_fit()
        self.model = the_fit.the_model
        self.suite = the_fit.suite
        self.log = the_fit.log
        #self.log(r'\n\n\nTry this out from mufitplot, is this working?')
        self.lastfit = the_fit.lastfit
        self.lastfits = the_fit.lastfits
        self.global_fit = the_fit.global_fit()
        self.fig = fig_fit
        self.fig_fft = fig_fft

        if not self.suite.loadfirst: 
            self.log('Sorry, no access to data... quitting mufitplot')
            ok = False
        else:
            ok = True 
            self.dashboard = the_fit.dashboard 
            # print(self.dashboard)
        if ok: 
            self.rotating_frame_frequencyMHz = rotating_frame_frequencyMHz
            self.guess = guess

            # review this after refurbish of fft
            #if "globpardicts_guess" in self.dashboard.keys():
            #    self.jsonmodel = "globpardicts_guess"
            #self.jsonmodel = "model_guess" 
            #if not self.guess:
            #    if "globpardicts_results" in self.dashboard.keys():   
            #        self.jsonmodel = "globpardicts_results"
            #    elif "model_results" in self.dashboard:
            #        self.jsonmodel = "model_result"  
           
            if plot_range is not None:
               self.plot_run(plot_range)

            if fft_range is not None:
                if lastfit in the_fit.__dir__(): # fft always plots fit as well
                    self.plot_fft(fft_range,real)
                else:
                    self.log('No fft of residues without a fit.')    
         
    def plot_run(self,plot_range):
        """
        recovers data and statistics from mufit.mumodel and plots fit result/guess

        All fit-types, and calib (uses suite.grouping alphas!)
        
        input::

            plot_range
                (start,stop)
                (start,stop,pack)
                (start_early,stop_early,pack_early,stop_late,pack_late)

        calls::

            chi via model._rebin_plot_(tup,lastfits)
                reloads rebinned data slice into 
                    model._x_, model._y_, model._e_
                    using mucomponents methods
                produces ndof, f, chi for the chosen slice
                relies on model 
        
        Draws either static or anim figures according to 
        (suite.single() and not suite.multi_groups())
        by tools.plot set_single_fit or set_sequence_fit

        Rot frame::

            model._asymmetry_(-1,-1) reloads unbinned data 
            tools.mixer, with scipy.special.erf filter, transforms to
                rrf_y, rrf_e    
            later rebinned with their fit functions 

        self is often implied, e.g. suite is self.suite, etc. 
        """

        from mujpy.tools.tools import derange, rebin, rshp
        from mujpy.tools.tools import get_run_title,  mixer
        from mujpy.tools.plot import set_single_fit, set_sequence_fit
        from numpy import ones, sqrt 

        ############################àààààààààààààààààààààà###
        # standard fit tools.plot has four main subplots    #
        #     plot_run passes the following lists           #
        #   data = [t, y, ey, f_res, tf, f, dy_fit]         #
        #   chi_dof = [nu_fit, chi_fit]                     #
        #   data_late = [t_late,y_late,ey_late,             #
        #                f_late_res,tfl,fl,                 #
        #                dy_fit_early,dy_fit_late]          #
        #   chi_dof_late = [nu_fit_early, nu_fit_late,      #
        #                   chi_fit_early, chi_fit_late,    #
        #                   w_early, W_late]                #
        #------------   subplots description    ----------  #
        # 1) data and fit [split into early and late]       #
        #                [if early_late = True]a            #
        # 1a)   data     errorbar(t,y,yerr=ey)              #
        #       fit      plot(tf,f)                         #    
        # 1b)   data errorbar(t_late,y_late,yerr=ey_late)   #
        #       fit      plot(tfl,fl)                       #
        # 2) residues, below data [also early_late]         #
        # 2a)   errorbar(t,y - fres,yerr=ey)                #
        # 2b)   errorbar(t_late,y_late-f_late_res)          #
        # 3) residues histogram                             #
        #       histogram(dy_fit[i])                        #
        #      [histogram(dy_fit_early[i],weights=w_early)  #
        #       histogram(dy_fit_late[i],weights=w_late)]   #
        # 4) info: [partial] chisquares, dof                #
        #               chi_fit and nu                      #
        #####################################################

        run_title = get_run_title(self.suite) # always a list, even for single
        string = 'global ' if self.global_fit else ''
        if self.guess:
            run_title = [title + ": "+string+"guess values" for title in run_title]
        else:
            run_title = [title + ": "+string+"fit results" for title in run_title]

        t = self.suite.time

        # rotating_frame needs unbinned asymm, asyme, stored in model._a_ model._ea_ for non calib
        # needs the same with the fit alphas for calib
        # rebin_plot uses fit alphas but rebins!
        # model._ asymmetry_plot uses rebin_plot, 
        # model._rebin_ does not work for B20 because _y_ is rshp and self._alpha is not 
        self.model._rebin_((0,self.suite.histoLength,1),self.lastfits) # loads start stop pack into model and loads _x_, _y_, _e_ 
                                                                       # linked in mufitplot as self.model._x_ == t, self.model._y_, self.model._e_
        # a,ea = self.model._asymmetry_slice(-1,-1,) # unbinned slices, 

        if self.rotating_frame_frequencyMHz: 
        # preload unbinned rotating frame data in self.rrf_y self.rrf_e
        # all other rrf frames obtained by rebinning rrf_y, rrf_e
            # new mixer, t ia always 1d, broadcast is implicit in the masking
            a_rrf, e_rrf, f_cut = mixer(t,rshp(self.model._y_),
                                 self.rotating_frame_frequencyMHz,
                                 e = rshp(self.model._e_)) # self.model._a_ -> a (del this note)
            self.rrf_y, self.rrf_e = self._plot_shape(a_rrf),self._plot_shape(e_rrf)
            # self.rrf_y, self.rrf_e are rotating frame unbinned data, stds
        
            rf_factor = 4*(t[1]-t[0])*f_cut

        fittup,errmsg = derange(self.dashboard["fit_range"],self.suite.histoLength-1)# range as tuple
        if errmsg: # errmgs comes only from script, mudashed checks in mufit
            self.log(errmsg,' **** wrong "fit_range" in json')
        fittup = fittup if len(fittup) == 3 else (fittup[0],fittup[1],1) # if pack is missing, does not happen with mudashed generated dashboard
        fit_start,fit_stop,fit_pack = fittup[0:3] # only one range, trailing in longer fittup ignored
        
        #############################
        # the actual fit full range #
        # t_fit,y_fit,ey_fit,f_fit  #
        #############################
        nu_fit, f_fit, chi_fit = self.chi(fittup) # fit ndof, f, chi2 & rebins self.model._x_, self.model._y_, self.model._e_
        t_fit, y_fit, ey_fit, f_fit = (rshp(self.model._x_),
                                       rshp(self.model._y_),
                                       rshp(self.model._e_),
                                       rshp(f_fit)
                                       ) # for dy_fit = (y_fit-y_fit)/ey_fit

        if self.rotating_frame_frequencyMHz:
            # get y_fit ey_fit instead by rebinnin the altready transformed unbinned rrf a, e
            _, y_fit, ey_fit = rebin(
                    self.suite.time,
                    self.rrf_y,
                    [fittup[0],fittup[1]],fittup[2],
                    e=self.rrf_e
                    )  # y_fit ey_fit in rot frame
            y_fit = self._plot_shape(y_fit)
            ey_fit = self._plot_shape(ey_fit)

            f_fit, _, _ = mixer(t_fit, f_fit, self.rotating_frame_frequencyMHz)
            f_fit = self._plot_shape(f_fit) # rrf fit function                   # fit in rot frame

        plottup,errmsg = derange(plot_range,self.suite.histoLength-1)
        if errmsg:
            plottup = fittup
            errmsg += '\nUsed fit range instead\nSwitch manually to Log tab'
            self.warn_msg = ['Check fit range!',errmsg]
        if len(plottup)==5: 
        #########################################
        # double range plot                     #
        #   early part                          #
        #########################################
            early_late = True
            start, stop, pack, last, packlate = plottup # required by rebin rrf late
        
            # t_late,y_late,ey_late,f_late_res:
            # compute only late pack data and function for residues, stats doesn't matter 
            lattup = (stop,last,packlate)
            _, f_late_res, _  = self.chi(lattup) # load rebinned rshp(self.model._x_), rshp(self.model._y_), rshp(self.model._e_)
            # f_late_res for calculating residues on data points 
            t_late,y_late,ey_late, f_late_res = (rshp(self.model._x_),
                                                 rshp(self.model._y_),
                                                 rshp(self.model._e_),
                                                 rshp(f_late_res)
                                                 ) # rebinned late data slice         

            # tfl,fl for late plot curve
            # same for denser plotting curve function, stats and data don't matter
            packfit = int(packlate/2)
            fltup = (stop, last, packfit)
            _,fl,_ = self.chi(fltup)
            tfl, fl = rshp(self.model._x_), rshp(fl)
            
            #plotfit = (start, stop, packfit)
            if self.rotating_frame_frequencyMHz: # (t_late,y_late,f_late_res,ey_late) the last three must be transformed to rrf
                _,y_late,ey_late = rebin(
                        self.suite.time,
                        self.rrf_y,
                        [start,stop],
                        packlate,
                        e=self.rrf_e
                        )
                f_late_res, _, _ = mixer(t_late, f_late_res, self.rotating_frame_frequencyMHz)
                f_late_res = self._plot_shape(f_late_res)
                fl, _, _ = mixer(tfl, fl, self.rotating_frame_frequencyMHz) 
                fl =  self._plot_shape(fl)
            # approx late stats, f, data (needed for residues)
            #fit_late_start = int(stop/packlate*fit_pack) # divides fit_range in early and late
            fitlattup = (stop,fit_stop,fit_pack) # for dy_fit_late histogram

            # redo the same with the original fit binning fit_pack, only for histo and chi2
            ratio = (fit_stop-stop+1)/(fit_stop-fit_start+1)
            nu_fit_late, f_fit_late, chi_fit_late = self.chi(fitlattup,ratio=ratio) # chi(t_fit_late,y_fit_late,ey_fit_late,pars)
            t_fit_late, y_fit_late, ey_fit_late, f_fit_late = (rshp(self.model._x_),
                                                               rshp(self.model._y_),
                                                               rshp(self.model._e_),
                                                               rshp(f_fit_late)
                                                               )

            # same approx early stats, f, data (needed for residues)
            fiteartup = (start,stop,fit_pack)
            ratio = (start-stop+1)/(fit_stop-fit_start+1)
            nu_fit_early, f_fit_early, chi_fit_early = self.chi(fiteartup,ratio=ratio) #chi(t_fit_early,y_fit_early,ey_fit_early,pars)
            t_fit_early, y_fit_early, ey_fit_early, f_fit_early = (rshp(self.model._x_),
                                                                   rshp(self.model._y_), 
                                                                   rshp(self.model._e_),
                                                                   rshp(f_fit_early)
                                                                   )
#            
#            # single slices as in fit 
#            if self.rotating_frame_frequencyMHz:
#                _,y_fit_early,ey_fit_early = rebin(self.suite.time,self.rrf_y,[plottup[0],plottup[1]],plottup[2],e=self.rrf_e)
#                f_fit_early = mixer(t_fit_early, f_fit_early,self.rotating_frame_frequencyMHz) 
        else:
        #########################
        # single range plot     #
        #   null the late part  #
        #########################
            early_late = False
            pack = 1
            chi_fit_late, nu_fit_late, chi_fit_early, nu_fit_early = None, None, None, None
            if len(plottup)==2: # plot start stop
                start, stop = plottup
                plottup = (plottup[0],plottup[1],1)
            else:
                start, stop, pack = plottup[:3]
#        self.log('plot_range= {}'.format(plot_range))
#        self.log('start, stop, pack = {},{},{}'.format(start, stop, pack))

        #############################################################
        # the following serve both for full range and for early range
        #############################################################
        nu_early, f_res, chi_early = self.chi(plottup[:3]) # chi(t,None,None,pars)
        t, y, ey, f_res = (rshp(self.model._x_),
                           rshp(self.model._y_),
                           rshp(self.model._e_),
                           rshp(f_res)
                           )

        packfit =  pack if pack==1 else int(pack/2)
        plotftup = (start, stop,packfit)
        _,f,_ = self.chi(plotftup)
        tf, f = (rshp(self.model._x_),
                 rshp(f)
                 )# self.chi does rebin(self.suite.time,asymm,[start,stop],packfit,e=asyme) 
#        else:
        if self.rotating_frame_frequencyMHz: # (t,y,f_res,ey) the last three must be transformed to rrf
                                             # (tf,f) non rebinned, the last must be transformed to rrf
            _,y,_ = rebin(
                    self.suite.time,
                    self.rrf_y,
                    [start,stop],pack,
                    e=self.rrf_e
                    )
            f_res, _, _ = mixer(t, f_res,self.rotating_frame_frequencyMHz)
            #ey = ey /sqrt(rf_factor) 
            f_res =  self._plot_shape(f_res)
            f, _, _ = mixer(tf, f,self.rotating_frame_frequencyMHz)
            f = self._plot_shape(f)
            #ey=ey/(sqrt(rf_factor)*2)
        # assume self.suite.single() 
        # prepare figure  
        fgroup = [self.suite.groups[k]['forward'] for k in range(len(self.suite.groups))]
        bgroup = [self.suite.groups[k]['backward'] for k in range(len(self.suite.groups))]
        alpha = [self.suite.groups[k]['alpha'] for k in range(len(self.suite.groups))]
        group = [fgroup, bgroup, alpha]
        dy_fit = (y_fit-f_fit)/ey_fit

        ########################################
        # data passed to set_figure_fit: 
        # exp data, fcn for residue plot  (t,y,ey,f_res)
        # time and fcn for model plot (tf,f)

        data = [t, y, ey, f_res, tf, f, dy_fit] # t, y, ey, f_res according to plottup[:3], 
                                                # good for double range early and for single range
                                                # tf f  same but half pack for fit
                                                # dy_fit from original fitfull range

        self.plot_data = [t,y,ey,tf,f] # for manual exports and comparison

        nu_fit = nu_fit if not self.rotating_frame_frequencyMHz else (
                            nu_fit*sqrt(rf_factor)*4)
        #print(f'nu_fit = {nu_fit:.1f}')
        chi_dof =[nu_fit,chi_fit]               # original fit

        if self.suite.single() and not self.suite.multi_groups():
        # single draws a static plot
            set_figure_fit = set_single_fit
        else:
        # many runs are dealt by animation
            set_figure_fit = set_sequence_fit
        # both plot data, fit, residues, chisquare stat histo, info
        #       by two separate methods, from mujpy.tools.tools.plot
        #       The static method expects 1d y, ey, f, dy arrays
        #       The anim method expects 2d y, ey, f, dy arrays
        #       Reshape in 

        if early_late:
            dy_fit_early = (y_fit_early-f_fit_early)/ey_fit_early
            dy_fit_late = (y_fit_late-f_fit_late)/ey_fit_late            
            w_early  = nu_fit*ones(t_fit_early.shape[0])/nu_fit_early
            w_late = nu_fit*ones(t_fit_late.shape[0])/nu_fit_late
            data_late = [t_late,y_late,ey_late,f_late_res,tfl,fl,dy_fit_early,dy_fit_late]
            chi_dof_late = [nu_fit_early,nu_fit_late,
                            chi_fit_early,chi_fit_late,
                            w_early,w_late]
        else:
            data_late, chi_dof_late = None, None

        #rf_factor = 2*(t[1]-t[0])*self.rotating_frame_frequencyMHz if (
        #                        self.rotating_frame_frequencyMHz) else 1 

        self.fig = set_figure_fit(self.plot_out,self.fig,self.model_name(),
                                    early_late,
                                    data,
                                    group,
                                    run_title,
                                    chi_dof,
                                    data_late,
                                    chi_dof_late,
                                    rrf=self.rotating_frame_frequencyMHz,
                                  )#,canvas=self.suite.canvas)
        
    def _plot_shape(self, a):
        """Remove a singleton row only for static single-group plots."""
        static = self.suite.single() and not self.suite.multi_groups()

        if static and a.ndim == 2 and a.shape[0] == 1:
            return a[0]
        return a

    def chi(self,tup,ratio=None):
        """
        reloads data and statistics through mufit.mumodel (mucomponents methods)

        input::

            tup,        (start, stop, pack)
            ``*ratio``   None, default
                        ratio, for partial nfit, if early_late
        
        output::

            ndof, number of degrees of freedom [*] for each 1d slice of self.model._y_
                [*] approxinated for global fits
            f, fit function, same dimension as self.model._y_
            chi2_r, reduced chisquare [*] of each 1d slice

        valid for any fit, A1, A20, A21*, B1, B20, B21*, C1*, C2*
        and their calib

        valid for estimated partial values in early_late plots 
        """

        from mujpy.tools.tools import rshp

        # Reload plotting data for the requested range and packing, already squeezed
        self.model._rebin_(tup, self.lastfits)

        y = self.model._y_
        e = self.model._e_
        f = self.model._add_plot_(self.model._x_, self.lastfits) # _add_plot_ provides the right shape

        A1, A20, A21, B1, B20, B21, C1, C2 = self.fit_types()
        n_runs = self.suite.nruns
        n_groups = len(self.suite.groups)

        nfit = self.lastfit.nfit
        if ratio:
            nfit *= ratio

        # Effective parameter count allocated to each plotted curve.
        if A21:
            parameters_per_curve = nfit / f.shape[0]
        elif B21:
            parameters_per_curve = self.lastfit.nfit / n_groups
        elif C1 or C2:
            parameters_per_curve = nfit / (n_runs * n_groups)
        else:  # A1, A20, B1, B20: independent fits
            parameters_per_curve = nfit

        ndata = y.size if A1 else y.shape[-1]
        ndof = ndata - parameters_per_curve

        squared_residuals = ((y - f) / e)**2

        if A1:
            chi2_r = squared_residuals.sum() / ndof
        else:
            chi_per_curve = squared_residuals.sum(axis=-1) / ndof
            if chi_per_curve.ndim != 1:
                raise ValueError(
                    f"Expected one chi-square per curve; "
                    f"residuals shape={squared_residuals.shape}, "
                    f"result shape={chi_per_curve.shape}, "
                    f"ndof={ndof}"
                )

            chi2_r = chi_per_curve.tolist()

        return ndof, f, chi2_r        

 
        # ratio must be the fraction (this-stop-this-start+1)/(last-start+1)
#        nfit = nfit if not ratio else nfit*ratio # estimated contribution
#
#        if A1: # 1d yin and f, par is a simple list
#            ndof = self.model._y_.size - nfit # degrees of freedom 
#            # chi2 = self.fit.lastfit.fval/ndof
#            chi2_r = (((self.model._y_-f)/self.model._e_)**2).sum()/ndof # exact
#        elif A21: # 2d yin and f, par is a list
#            n_groups = f.shape[0]
#            ndof = self.model._y_.shape[-1] - nfit/n_groups # approximate
#            chi2_r = []
#            for kgroup in range(n_groups):
#                chi2 = (((self.model._y_[kgroup,:]-f[kgroup,:])/self.model._e_[kgroup,:])**2).sum()/ndof
#                chi2_r.append(chi2) # list of n_groups approximate chi2_r
#        elif A20 or B1: # suite 2d yin and f, par is a list of lists
#            ndof = self.model._y_.shape[-1] - nfit # exact, all equal
#            chi2_r = []
#            for k in range(len(self.lastfits)): # either ngroups (A20) or nruns (B1) or 1 (C1)
#                chi2 = (((self.model._y_[k,:]-f[k,:])/self.model._e_[k,:])**2).sum()/ndof
#                chi2_r.append(chi2) # list of n_groups/n_runs exact chi2_r
#        else: # if B20 or B21 or C1 or C2: # 3d yin and f, par is a list of lists 
#            nfit = nfit if B20 else self.lastfit.nfit/n_groups if B21 else nfit/(n_runs*n_groups)
#            ndof = self.model._y_.shape[-1] - nfit
#            chi2_r = []
#            for krun in range(n_runs):
#                for kgroup in range(n_groups):
#                    chisquare = (((self.model._y_[krun*n_groups+kgroup,:]-f[krun*n_groups+kgroup,:])/self.model._e_[krun*n_groups+kgroup,:])**2).sum()/ndof
#                    chi2_r.append(chisquare)
#        return ndof, f, chi2_r
    
    def model_name(self):
        """
        returns model name (e.g. 'mlbg')

        used by plot_run
        """

        model = self.dashboard["model_guess"]
        return ''.join([component["name"] for component in model]) 

    def model_name_fft(self):
        """
        returns model name (e.g. 'mlbg')

        used by plot_run
        """

        model = self.dashboard["model_guess"]
        return ''.join([component["name"] for k,component in enumerate(model) if self.model._include_components[k]]) 


#"""
################################
# FFT methods, to be refurbished
################################
#"""

    def choosefftplot(self,fft_range,real):    
        """
        either amplitude or power fft of residues (refurbish!)

        distinguishes::

            single - multi run
            single - multi group
            sequential-global  
        """

        from mujpy.tools.tools import function_multi_in_components
        from mujpy.tools.tools import get_nruns, int2min, int2min_multigroup
        from numpy import array

        # single - multi run sequential  A1 B1 both produce list of pars 
        # single - multi group sequential A1 A20 both produce list of pars 
        # multi run sequential multi group global B2 produces list of pars
        # multi group global A21 produces par
        # multi run global C1 produces par
        # multi run multi group global C2 produces pari

        # must simplify, pars are already in self.pars, asymm, asyme are obtained with 
        #if self.suite.single():
        #    if self.suite.multi_groups(): # A2
        #        self.log('Multigroup fft animation: toggle pause/resume by clicking on the plot')
        #        if sum(function_multi_in_components(self.dashboard)): # A21 single chi2
        #            #userpars = "userpardicts_guess" if self.guess else "userpardicts_results"
        #            #pardicts = self.dashboard[userpars]
        #            pars,_,_,_,_,_ = int2min_multigroup(self.dashboard,self.suite.runs,guess=self.guess)
        #            # ok = self.single_fft_plot_multi_global(fft_range,pars,real)
        #        else: # A20 as many chi2 as groups now results are saved in self.lastfits
        #            if self.jsonmodel=="model_result":
        #                pars = [array(lastfit.values) for lastfit in self.lastfits]
        #            else:
        #                par,_,_,_,_,_ = int2min(self.dashboard,self.suite.runs)                    
        #                pars = [array(par) for k in range(len(self.suite.groups))]
        #        asymm, asyme = self.suite.asymmetry_multigroup()
        #    else:  # A1 simple single plot
        #        pars,_,_,_,_,_ = int2min(self.dashboard,self.suite.runs)
        #        # ok = self.single_fft_plot(fft_range,pars,real)
        #        asymm, asyme = self.suite.asymmetry_single(self.suite._the_runs_[0],0)
        #else: 
        #    if 'userpardicts_guess' in self.dashboard:
        #        if not self.suite.multi_groups(): # C1, userpardicts no multigroup
        #            self.log('Multirun fft animation: toggle pause/resume by clicking on the plot')
        #            pass# not yet
        #        else: 
        #            self.log('Multi group and run fft animation: toggle pause/resume by clicking on the plot')
        #            if self.global_fit: # C2
        #                pass# not yet
        #            else: # B21 userpardicts, function_multi_in_components no tilde_incomponents
        #                pars = [] 
        #                # not yet
#       #                 for run in get_nruns(self.suite):
#       #                     par = 
#       #                     pars.append(par)
        #    else:
        #        pars = [] 
        #        if self.suite.multi_groups(): 
        #            for run in get_nruns(self.suite): # B1 no multigroup
        #                for group in self.suite.groups: # or B20 no userpardicts multigroup
        #                    par,_,_,_,_,_ = int2min(self.dashboard,self.suite.runs)
        #                    pars.append(par)
        #                    asymm, asyme = self.suite.asymmetry_multirun_multigroup()
        #        else:
        #            for run in get_nruns(self.suite): # B1 no multigroup
        #                par,_,_,_,_,_ = int2min(self.dashboard,self.suite.runs)
        #                pars.append(par)
        #            asymm, asyme = self.suite.asymmetry_multirun(0)
        #        # ok = self.sequential_fft_plot(fft_rangepars,real)

        a, ea = self.suite.asymmetry_slice(-1,-1) # unbinned slices,
        # pars is a list of np.array of parameters, one array per fit
        self.plot_fft(fft_range,pars,a,ea,real)
 
    def plot_fft(self,fft_range,real):
        """
        recovers data and statistics from mufit.mumodel and plots selected residues fft 

        All fit-types, and calib (uses suite.grouping alphas!)
        
        input::

            fft_range (start MHz, stop MHz, LB)

        calls::

            chi via model._rebin_plot_(tup,lastfits)
                reloads rebinned data slice into 
                    model._x_, model._y_, model._e_
                    using mucomponents methods
                produces ndof, f, chi for the chosen slice
                relies on model and model._include_components 
        
        Draws either static or anim figures according to 
        (suite.single() and not suite.multi_groups())
        by tools.plot set_single_fit or set_sequence_fit

        self is often implied, e.g. suite is self.suite, etc. 
        """

        from mujpy.tools.tools import derange, rebin, rshp
        from mujpy.tools.tools import get_run_title,  mixer
        from mujpy.tools.plot import set_single_fit, set_sequence_fit
        from numpy import ones, exp, broadcast_to, linspace, sqrt, mean, fft
        from numpy import hstack, linspace, zeros, mgrid 

        run_title = get_run_title(self.suite) # always a list, even for single
        string = ': global ' if self.global_fit else ''
        #if self.guess:
        run_title = [title + string for title in run_title]
        #else:
        #    run_title = [title + ": "+string+"fit results" for title in run_title]

        t = self.suite.time

        fittup,_ = derange(self.dashboard["fit_range"],self.suite.histoLength-1)# range as tuple
        # already checked by previous plot fit
        fit_start,fit_stop,fit_pack = fittup[0:3] # only one range, trailing in longer fittup ignored

       
        ##############################
        # the fit range              #
        # t_fit,y_fit,ey_fit,f_fit,f #
        ##############################
        _, f_included, _ = self.chi(fittup) # partial fit f & rebins self.model._x_, ._y_, ._e_
        # fit components already selected in self.model._include_components
        t_fit, y_fit, ey_fit, f_included = (rshp(self.model._x_),
                                            rshp(self.model._y_),
                                            rshp(self.model._e_),
                                            rshp(f_included)
                                            )# 
        self.model._include_all_() # reset  to full model
        # _, f, _ = self.chi(fittup) # full best fit, what for? unused?
        # f = rshp(f) # unused?
        dt, max_freq  = self.model._x_[1] - self.model._x_[0], 1/(2*dt)
        ffttup, errmsg = derange(fft_range, max_freq) # three floeats, already checked in mudashed
        fstart, fstop, fsigma = ffttup[0], ffttup[1], ffttup[2]
        t = t_fit-t_fit[0] # starts from 0, for the filter
        filter_apo = exp(-(t*fsigma)**3) # hypergaussian filter mask
        filter_apo /= filter_apo.sum()*dt # approx normalization

        fft_amplitude = fft.fft((y_fit - f_included)*filter_apo) # fft of aodized residues

    def oldplot_fft():

        """
        plots fft of residues just for self.suite._the_runs[0], to start with

        input::

            fft_range, start, stop, sigma (LB) MHz
            pars list, (single, calib) or list of lists (sequence)
            asymm, asyme  1d (single, calib) or 2d (sequence)

        uses data as dictated by self.dashboard["fit_range"]
        
        calls::

            self.chi_fft (only for model function) 
            set_single_fft or set_sequence_fft, from tools.plot
            first version single only
                produces actual figures
                using tools.plot functions
        """

        from mujpy.tools.tools import derange, rebin, autops, ps
        from mujpy.tools.tools import get_run_title
        from mujpy.tools.plot import set_figure_fft
        from copy import deepcopy
        from numpy import ones, exp, linspace, sqrt, mean, fft
        from numpy import hstack, linspace, zeros, mgrid


        run_title = get_run_title(self.suite)    # always a list, even for single 
        string = 'global ' if self.global_fit else ''  
        if len(self.suite.groups)>1:
            strgrps = [groups['forward']+'-'+groups['backward'] for groups in self.suite.groups]
        else:
            strgrps = self.suite.groups['forward']+'-'+self.suite.groups['backward']
        if self.guess:
            if len(run_title)==len(self.suite.groups):
                run_title = [runtitle + " ("+string+"guess) group" + strgrp for runtitle,strgrp in zip(run_title,strgrps)]
            else:
                run_title = [runtitle + " ("+string+"guess)" for runtitle in run_title]
        else:
            if len(run_title)==len(self.suite.groups):
                run_title = [runtitle + " ("+string+"fit) group" + strgrp for runtitle,strgrp in zip(run_title,strgrps)]
            else:
                run_title = [runtitle + " ("+string+"fit)" for runtitle in run_title]
        #############################
        # rebinning of data as in fit 
        # this works for single 
        # and for sequential
        #############################
        fittup,errmsg = derange(self.dashboard["fit_range"],self.suite.histoLength-1) # range as tuple
        if errmsg: # this can happen only from script, mudashed checks in mufit
            self.log(errmsg,' **** wrong "fit_range" in json')
        fit_pack = 1
        if len(fittup)==3: # plot start stop pack
            fit_start, fit_stop, fit_pack = fittup[0], fittup[1], fittup[2]
        elif len(fittup)==2: # plot start stop
            fit_start, fit_stop = fittup[0], fittup[1]

        t_fit,y_fit,ey_fit = rebin(self.suite.time,asymm,[fit_start,fit_stop],fit_pack,e=asyme)

        f_fit_res, f_fit = self.chi_fft(t_fit,y_fit,*pars) # returns both partial and full model
        
        # collects all shorthands as text in the fft plot, passed, not used
        fgroup = [self.suite.groups[k]['forward'] for k in range(len(self.suite.groups))]
        bgroup = [self.suite.groups[k]['backward'] for k in range(len(self.suite.groups))]
        alpha = [self.suite.groups[k]['alpha'] for k in range(len(self.suite.groups))]
        group = [fgroup, bgroup, alpha]
        
        dt = t_fit[1]-t_fit[0]  # time bin
        fmax = 0.5/dt  # max frequancy available
        l = (fit_stop-fit_start)//fit_pack # floor division, dimension of data
        df = 1/(dt*l)
        n = 2*l # not a power of 2, but surely even
        nf = hstack((linspace(0,l,l+1,dtype=int), linspace(-l+1,-1,l-2,dtype=int)))
        dfa = 1/n/dt         # digital frequency resolution
        f = nf*dfa  # all frequencies, l+1 >=0 followed by l-1 <0

        fstart, fstop, fsigma = float(fft_range[0]), float(fft_range[1]), float(fft_range[2])
        start, stop = int(round(fstart/dfa)), int(round(fstop/dfa)) # slice bins
        f = deepcopy(f[start:stop]) # selected slice

# asymmetry has 1,2,3 dimensions to distinguish run from group
# here they are on same par: the data are reshaped into a 2 d array
        if len(asymm.shape)==1:
            y = zeros(n) # for data zero padded to n
            yf = zeros(n) # fit function for rephasing, zero padded to n
            ey = zeros(n)
            y[0:l] = y_fit[fit_start:fit_stop] - f_fit_res # zero padded partial residues
            yf[0:l] = f_fit # full model
            ey[0:l] = ey_fit[fit_start:fit_stop] #  slice of time stds
            t = dt*linspace(0,n-1,n)
        elif len(asymm.shape)==2:
            y = zeros((y_fit.shape[0],n)) # for data zero padded to n
            yf = zeros((y_fit.shape[0],n)) # fit function for rephasing, zero padded to n
            ey = zeros((ey_fit.shape[0],n))
            y[:,0:l] = y_fit[:,fit_start:fit_stop]- f_fit_res # zero padded partial residues
            yf[:,0:l] = f_fit
            ey[:,0:l] = ey_fit[:,fit_start:fit_stop] #  slice of time stds
            _,t = dt*mgrid[0:asymm.shape[0],0:n]
        else: # 3 is reshaped to 2d
            nruns,ngroups = asymm.shape[0], asymm.shape[1]
            y = zeros((nruns*ngroups,n)) # for data zero padded to n
            yf = zeros((nruns*ngroups,n)) # fit function for rephasing, zero padded to n
            ey = zeros((nruns*ngroups,n))
            y[:,:,0:l] = y_fit[:,:,fit_start:fit_stop]- f_fit_res # zero padded partial residues
            yf[:,:,0:l] = f_fit # zero padded full fit function
            ey[:,:,0:l] = ey_fit[:,:,fit_start:fit_stop] #  slice of time stds
            y = y.reshape(nruns*ngroups,n)  # reshaped to 2d
            yf = yf.reshape(nruns*ngroups,n)  # reshaped to 2d
            ey = ey.reshape(nruns*ngroups,n)  # reshaped to 2d
            _,t = dt*mgrid[0:nruns*ngroups,0:n] # time for zero padded data
        filter_apo = exp(-(t*fsigma)**3) # hypergaussian filter mask
                                           # is applied as if first good bin were t=0
        filter_apo = filter_apo/filter_apo.sum(axis=1)[0]/dt # approx normalization
        dfa = 1/n/dt         # digital frequency resolution
        y *= filter_apo # zero padded, filtered partial residues
        yf *= filter_apo # zero padded, filtered full fit function
        ey *= filter_apo # filteres 
        fft_e = (sqrt(mean(fft.fft(ey)**2,axis=-1))).real#.reshape(ey.shape[0],1)*ones(y.shape) # one per asymmetry
        fft_amplitude = fft.fft(y)  # amplitudes (complex), matrix with rows fft of each run
        fftf_amplitude = fft.fft(yf)  # amplitudes (complex), same for fit function
        if real:
            ########################
            # REAL PART
            # APPLY PHASE CORRECTION
            # try acme
            ########################
            if len(y_fit.shape)==1:
                fftf_amplitude[start:stop], p0, p1, out = autops(fftf_amplitude[start:stop],'acme') # fix phase on theory 
                out = out[:out.index('\n')]
                self.log('Autophase: '+out)
                fft_amplitude[start:stop] = ps(fft_amplitude[start:stop], p0=p0 , p1=p1).real 
                ap = deepcopy(fft_amplitude[start:stop].real)
                apf = deepcopy(fftf_amplitude[start:stop].real)            
            else:
                for k in range(fftf_amplitude.shape[0]):
                    fftf_amplitude[k,start:stop], p0, p1, out = autops(
                                              fftf_amplitude[k,start:stop],'acme') # fix phase on theory 
                    out = out[:out.index('\n')]
                    self.log('Autophase {}: '.format(k)+out)
                    # fft_amplitude[k,start:stop], p0, p1, out = autops(fft_amplitude[k,start:stop],'acme') # fix phase on theory 
                    fft_amplitude[k,start:stop] = ps(fft_amplitude[k,start:stop],p0=p0,p1=p1).real # same correction as theory
                ap = deepcopy(fft_amplitude[:,start:stop].real)
                apf = deepcopy(fftf_amplitude[:,start:stop].real)            
            ylabel = 'FFT Real part [arb. units]'
        else:
            ##################
            # POWER
            ##################
            if len(asymm.shape)==1:
                ap = fft_amplitude.real[start:stop]**2+fft_amplitude.imag[start:stop]**2
                apf = fftf_amplitude.real[start:stop]**2+fftf_amplitude.imag[start:stop]**2
            else:
                ap = fft_amplitude.real[:,start:stop]**2+fft_amplitude.imag[:,start:stop]**2
                apf = fftf_amplitude.real[:,start:stop]**2+fftf_amplitude.imag[:,start:stop]**2
            ylabel = 'FFT Power [arb. units]'
        self.fig_fft = set_figure_fft(self.fig_fft,self.model_name_fft(),ylabel,
                                    f,
                                    ap,
                                    apf,
                                    fft_e,
                                    group,
                                    run_title)
#        self.the_model._include_all_() # usual.the_model.mode: all components included
        
    def chi_fft(self,t_fit,y_fit,*pars):
        """
        returns f for the fft of residues

        for the moment works only for single or sequential fits
        """

        from mujpy.tools.tools import int2_method_key, cstack
        from numpy import vstack
        the_model = self.the_model
        # can be done without load, use new self._load
        method_keys = int2_method_key(self.dashboard,self.the_model)
        self.the_model._load_(t_fit,y_fit,method_keys) # wrong must pass rangetup to self.the_model
        fft_include_components = []      
        for component in self.dashboard["model_guess"]:
            if "fft" in component.keys():
                fft_include_components.append(component["fft"]) # conditionally subtract component
            else:
                fft_include_components.append('False') # fft of data if fft is not in model dict
        self.the_model._fft_init(fft_include_components) # sets 
        # distinguish list from list of lists 
        # this applies to A20 single run multigroup sequential fits
        fres = self.the_model._add_fft_(t_fit,y_fit,*pars)
        if isinstance(pars,tuple):
            f = cstack(t_fit,*pars)
        else: 
            self.the_model._add_(t_fit,*pars)
 
        return fres, f

