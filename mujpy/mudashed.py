class dashed(object):
    """
    ipywidgets GUI fit editor for jupiter nb, hence voila, produces dashboard.json files, fits, ...

    a GUI interface::

        1. insert the data path, press DL and choose the first run
        2. edit Group0 [Groups ... for multi group] or load a standard grouping with LG 
        3. insert the run # in the run list; Enter of press RL
        4. insert [NG (number of globals)], the MN model acronym + Enter, or LL load last, or LF load a fit model  
        5. Press Fit or Plot guess.

    input __init__ ``**kwargs`` (defaults)::

        facility='PSI' not really used
        test = None, option 'gps', for setting up the demo environment
                (see ReadTheDocs)
    """


##########################
# INIT
##########################
    def __init__(self,facility='PSI',test=None):
        '''
        Launches the gui, class to be invoked in Jupyter notebook
        '''
 
        from mujpy.tools.tools import make_copy
        from ipywidgets.widgets import Output
        from os import getcwd, mkdir, symlink, listdir
        from os.path import isdir, join 

        self.startuppath = getcwd()
        self.facility = facility
        self.mudashed_width = '900px'   
        self.output_width = '900px'
        self.textheight = '23px'
        self.labelheight = '23px'
        self.buttonheight = '48px'

        self.suite_button_color = '#d6cbbf'
        self.command_button_color = '#97b3ae'
        self.global_button_color = '#c29c94'
        self.model_button_color = '#c0b1ab'
    

        # initialize dashboard, a dictionary
        # self.log = self.suite.console
        #self.root = None # initialize for tkinter
        self.fig_fit = None
        self.fig_fft = None
        writeable_folder = make_copy(test) # if test returns data_dir(acting also as True)
        #print(f'writeable {writeable}')
        if writeable_folder: # normal and test mode
            self._gui_output = Output()
            display(self._gui_output)
            self.test = test # needed in self.board

            if test: 
                self.data_dir = writeable_folder # if test make_copy returns data_dir
                self.start_gui() # start anyway, no link required
            else: # create data if not there already
                datafile = join(self.startuppath,'data')
                if not isdir(datafile): mkdir(datafile) # now data/ exists for sure
                psi_yyyy = '/psi.ch/group/lmu/public/data/' # if running at psi make link to /psi.ch
                if isdir(psi_yyyy): # this mujpy is run at psi
                    content = listdir(datafile)
                    psilink = False
                    for b in [a for a in content if 'psi' in a]:
                        if isdir(join(datafile,b)): psilink = True  # a link already exists
                    if not psilink:
                        from ipywidgets.widgets import Select
                        from datetime import datetime
                        from mujpy.tools.tools import ipyw_select
                        options=['cancel','gps','gpd','vms','hal','flame','lem']
                        select = Select(description = 'Which instrument are you running on?', 
                                        options = options, 
                                        value = None) 
                        options.pop(0)
                        def on_RB(answer):
                            instrument = answer
                            yyyy = str(datetime.now().year)
                            source = join(psi_yyyy,instrument,'his',yyyy)
                            destination = join(datafile,'psi-'+instrument+'-'+yyyy)
                            if instrument in options: 
                                symlink(source,destination)
                            self.start_gui() # starting at psi but do not want the link
                        ipyw_select(select,on_RB) # launch the selection, only activating on_RB will proceed with start_gui
                        with self._gui_output:
                            display(select)
                    else: # at psi and /psi.ch link exists already
                        self.start_gui() 

                else: # this is not test and it is run outside psi
                    self.start_gui()
        else: # start outside %HOME
            print('please start from a writeable folder')

    def start_gui(self):
        """check matplotlib backend and launch dashed gui"""

        from matplotlib import get_backend
        backend = get_backend().lower()
        self._qt_dispatcher = None 
        if backend in {"qtagg", "qt5agg", "qtcairo", "qt5cairo"}:
            from mujpy.tools.qt_dispatcher import QtDispatcher
            # this new Qt dispatcher can also divert erro messages to the Log tab. Not nice but more certain to be seen
            self._qt_dispatcher = QtDispatcher(log=self.log)
        self.board() # dashed gui

    def log(self, string):
        """Append log text directly to the dashboard Output widget."""

        self.board_box.append_stdout(str(string) + "\n")

    def _global(self):
        """
        True for self.dashboard with "globpardicts_guess" key
        """

        return "globpardicts_guess" in self.dashboard.keys()

    def _hash(self):
        """True if global and at least one flag is '#' in globpardicts"""
        
        if self._global():
            return any([pardict['flag']=='#' for pardict in self.dashboard["globpardicts_guess"]])
        else:
            return False

    def _C12(self):
        """
        True if fit is C1 or C2 - coincides with self._hash(), based on self.dashboard
        """

        return self._hash() 

    def _C1(self):
        """
        True for C1 fit, based on self.dashboard
        """

        return self._C12() and not self._function_multi()

    def _C2(self):
        """
        True for C2 fit, based on self.dashboard
        """

        return self._C12() and self._function_multi()

    def _function_multi(self):
        """
        True for A21, B21, C2 (global multigroup), based on self.dashboard
        """

        return any(['function_multi' in pardict.keys() for component in self.dashboard['model_guess'] for pardict in component['pardicts']])

    def _AB21(self):
        """
        True if global and function_multi in model_guess, based on self.dashboard
        """
    
        return self._global() and self._function_multi()

    def _multigroup(self):
        """
        True if len(self.suite.groups)>1
        """

        return len(self.suite.groups)>1

    def _multirun(self):
        """
        True if self.suite.nruns>1
        """

        return self.suite.nruns>1

    def _on_add_del_plot(self,kp,change):
        """
        callback for global parameter last Dropbox widget: add, del or subplot parameter 

        input::

            kp index of calling parameter
        
        invoke as::

            widget.observe(partial(_on_add_del_plot,kp))
        """
        from mujpy.tools.tools import widg2pardicts, pardicts2widgets
        from functools import partial as addkwarg
        if change['type'] == 'change' and change['name'] == 'value':
            value = change['new']
            drop = change['owner']
            pardicts, _, error = widg2pardicts(self.global_box,edit=True) # list or pardicts 
            flags = ['~','!','#']
            if error:
                self.log(error)
                return
            elif value == '+-':
                return
            elif value in ['add','del']:
                # unobserve the selected pardict +- drop
                drop.unobserve(self._pardicts_observers[kp],names='value'),
                #left, right = self.global_box.children[1].children[0], self.global_box.children[1].children[1]
                #for k,callback in enumerate(self._pardicts_observers):
                #     # unobserve all drops
                #     kc2 = -(k//-1) # ceil(k/2) 
                #     if k <= kc2:
                #        left.children[k+1].children[6].unobserve(callback,names='value')
                #     else:
                #        right.children[k-kc2+1].children[6].unobserve(callback,names='value')
                drop.value='+-'
                # restart: add or remove from pardicts
                if value=='add':
                    pardicts.insert(kp+1,{'name':'','value':'0.0','flag':'~','error':0.0002,'limits':[None,None]})
                    self.NG_int.value += 1
                else:
                    # remove
                    pardicts.pop(kp)
                    self.NG_int.value -= 1
                # now redraw all pardicts
                self.global_box.children, self._pardicts_observers = pardicts2widgets(
                                                    pardicts,
                                                    flags,
                                                    self.NG_int.value,
                                                    self._on_add_del_plot
                                                    )
                # pardicts2widgets inkoves glob2widgets for each pardict 
                # assigning the appropriate partial callback that will ass the pardict index kp
                # it returns [global_title,HBox([VBox(left_column),VBox(right_column)])]    
                # and the new list of partial callbacks 
            else: # must be a plot index
                # nothing happens
                try: 
                    self.log('This will plot parameter {} vs. runs in subplot {} (not yet!)'.format(kp,int(value)))
                except:
                    self.log('change["new"] = {} is not a string integer'.format(value))

    def _draw_qt(self, guess, plot_range, rotfreq):
        """required only to display animation with the Qt backend GUI thread"""

        from mujpy.mufitplot import mufitplot
        from mujpy.tools.tools import ipyw_warning_dial, show_hide_tab
        the_plot = mufitplot(
            plot_range,
            self.fit,
            guess = guess,
            rotating_frame_frequencyMHz=rotfreq,
            plot_out=None,
            fig_fit=self.fig_fit,
        )
        self.fig_fit = the_plot.fig
        self.plot_data = the_plot.plot_data
        if the_plot.warn_msg:
            overlay = ipyw_warning_dial(title = the_plot.warn_msg[0],
                                message = the_plot.warn_msg[1])
            show_hide_tab(overlay,self.on_modal_display_change,self.tab) 
        return self.fig_fit 

    def dashboard_suite_mismatch(self):
        """check if dashboard and suite are incompatible"""

        from mujpy.tools.tools import derange, ipyw_warning_dial, show_hide_tab
        KO, msg = False, ''
        if self._global():
            title = 'Global fit & suite model mismatch'
            # global fit, check that groups and run list agree with dashboard
            if self._AB21() or self._C2(): # based on self.dashboard
                if not self._multigroup(): # based on self.suite
                    msg = ('Presume a multigroup C2, A21 or B21 fit'
                         '\n(model functions contain ";")'
                         '\nbut only 1 group present.')
                    KO = True
            if not self._hash():
                if not self._multigroup():
                    msg = ("Global fit on just 1 group must have a '#' flag."
                         "\nSwitch to sequential or to C1 fit (insert '#')")
                    KO = True
            if self._C12(): # based on self.dashboard
                if not self._multirun: # based on self.suite
                    msg = ('Presume a C1 or C2 fit'
                        '\n("#" in global parameters)'
                        '\nRun list contains one run.')
                    KO = True
                elif self._C1() and self._multigroup(): # based on self.dashboard and based on self.suite 
                    msg = ('Presume a C1 fit'
                          '\n ("#" global flags, no ";" in model functions)'
                          '\nMore groups exist.')
                    KO = True
        else:
            title = 'Single fit & suite model mismatch'
            if self._function_multi():
                KO = False
                msg = "Remove ';' from model function"

        plot_range = self.command_1.children[8].value
        p, errmsg = derange(plot_range, self.suite.histoLength-1)
        if errmsg:
            msg += f'\n***************\n* plot range error:\n{errmsg}'
            KO = True
        if KO:
            overlay = ipyw_warning_dial(title = title,
                                        message = msg)
            show_hide_tab(overlay,self.on_modal_display_change,self.tab)                
        return KO

    def do_plot(self,guess):
        """Invoke mufitplot in agreement with either qt or ipympl backends

        input::
            
            guess       bool, passed to mufitplot guess=guess 
        """

        from matplotlib import get_backend 
        from matplotlib.pyplot import ioff
        from functools import partial
        rotfreq = self.command_1.children[9].value
        plot_range = self.command_1.children[8].value
        is_ipympl = "ipympl" in get_backend() or get_backend() == 'widget'

        self.figure_box.outputs = ()
        if is_ipympl:
            from mujpy.mufitplot import mufitplot
            with ioff():
                the_plot = mufitplot(
                        plot_range,
                        self.fit,
                        guess = guess,
                        rotating_frame_frequencyMHz=rotfreq,
                        plot_out=self.figure_box,
                        fig_fit=self.fig_fit,
                        )
                self.fig_fit = the_plot.fig
                self.plot_data = the_plot.plot_data
                if the_plot.warn_msg:
                    overlay = ipyw_warning_dial(title = the_plot.warn_msg[0],
                                        message = the_plot.warn_msg[1])
                    show_hide_tab(overlay,self.on_modal_display_change,self.tab)
        elif self._qt_dispatcher is not None:
            self._qt_dispatcher.submit(
                partial(self._draw_qt, guess, plot_range, rotfreq)
            )
        else:
            raise RuntimeError(
                f'Unsupported plotting backend: {get_backend()}. '
                'Run %matplotlib ipympl or %matplotlib qt '
                'before creating the dashboard.'
            )

    def _on_Fit(self,b):
        """
        invokes mufit and muplotfit extracting their args from the widgets

        callback::

            self.fit = mufit(self.suite,
                            dashboard_file,
                            dash_log = self.log)
            if  "ipympl" not in get_backend() and get_backend() != 'widget': self._qt_dispatcher()
            the_plot = mufitplot(plot_range,
                                 self.fit,
                                 rotating_frame_frequencyMHz =rotfreq,
                                 plot_out=self.figure_box,
                                 fig_fit=self.fig_fit)

        mufitplot graphics pops up with Qt, in Output with ipympl
        """

        import json
        from mujpy.mufit import mufit
        from mujpy.tools.tools import ipyw_warning_dial, show_hide_tab


        dashbd = self.build_dashboard_from_widgets() # checks widgets before building dashboard
        if not dashbd: return # dialog already shown, failed one of:
                                # {empty or duplicate names, 
                                #  3 consecutive values = 0,
                                #  values outside limits,
                                #  function math syntax,
                                #  0 <= get_indices < kmax, 
                                #  kmax = NG_int.value] 
                                # this parameter index (single fit)
        
        if self.dashboard_suite_mismatch(): # check consistency of dashboard with suite
            return # errors already produced their message dialods

        dashboard_file = self.suite.__fitpath__+'dashed.json'

        with open(str(dashboard_file),'w',encoding='utf-8') as f:
            json.dump(self.dashboard,f, indent=4) # mufit wants to read this from a file

        # TEMPORARY COMMENT TO KEEP ALL DEBUG LOGS
        self.board_box.outputs = ()
        # clears log
        scan = self.csv_order.value
        self.fit = mufit(self.suite,dashboard_file,dash_log = self.log,scan=scan,dashed=True) # writes text to board_box
        self.tab.selected_index = 2
        if self.fit.abort_msg: # fail empty suite, fit range, json load, check_pardicts 
            overlay = ipyw_warning_dial(title = self.fit.abort_msg[0],
                                        message = self.fit.abort_msg[1])
            show_hide_tab(overlay,self.on_modal_display_change,self.tab)
            return

        self._refresh_csv_selection()

        if self.fit.dofit:
            self._refresh_stacked_selection()

        guess = False
        self.do_plot(guess) # 

        if self.fit.notconverged:
            title = "Minuit did not converge"
            message = ("Some fit[s] did not converge."
                     "\nCheck Log for correlations."
                     "\nFor verbose Minuit output run"
                     "\n'the_dash.fit.lastfit' in a new cell)"
                       )
            overlay = ipyw_warning_dial(title = title,
                                        message = message)
            show_hide_tab(overlay,self.on_modal_display_change,self.tab)


    def _on_Plot(self,b):
        """
        invokes mufit and mufitplot extracting their args from the widgets

        callback invokes::

            self.fit = mufit(self.suite,
                            no_fit = guess,
                            dash_log = self.log)
            if  "ipympl" not in get_backend() and get_backend() != 'widget': self._qt_dispatcher()
            the_plot = mufitplot(plot_range,
                                 self.fit,
                                 rotating_frame_frequencyMHz =rotfreq,
                                 plot_out=self.figure_box,
                                 fig_fit=self.fig_fit)

        mufitplot graphics pops up with Qt, in Output with ipympl
        """
        
        import json
        from mujpy.mufit import mufit
        from mujpy.tools.tools import ipyw_warning_dial, show_hide_tab

        if self.build_dashboard_from_widgets(): # creates self.dashboard and returns True if no validation raise occurred
            if self.dashboard_suite_mismatch(): # check consistency of dashboard with suite
                return # errors already produced their message dialods

            dashboard_file = self.suite.__fitpath__+'dashed.json'

            with open(str(dashboard_file),'w',encoding='utf-8') as f:
                json.dump(self.dashboard,f,indent=4) # mufit wants to read this from a file

            guess = self.command_1.children[6].value=='Guess'
            if 'fit' not in self.__dir__() or guess: # do only if not done before
                 self.fit = mufit(self.suite,dashboard_file,no_fit = guess, dash_log = self.log, dashed = True) # writes text to board_box
            self.tab.selected_index = 2
            if self.fit.abort_msg: # fail empty suite, fit range, json load, check_pardicts
                overlay = ipyw_warning_dial(title = self.fit.abort_msg[0],
                                            message = self.fit.abort_msg[1])
                show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                return
            
            self.do_plot(guess)

    def build_or_rebuild_commad_2ndrow(self):
        """
        builds or rebuilds second row self.command_1 of mudashed command_box

        """

        from ipywidgets.widgets import Layout, Button, Label, Text, Dropdown, FloatText
        command1_width = ['10%','5%','10%','5%','6%','12%','10%','5%','16%','10%','8%','5%','8%','10%']
        stop = 20000 if int(self.suite_box.children[0].children[5].value) > 20000 else int(self.suite_box.children[0].children[5].value)
        pack = 40 if stop > 5000 else 1
        fit_range_default = '0,'+str(stop)+','+str(pack)
        fit_range = self.dashboard['fit_range'] if 'dashboard' in self.__dir__() else fit_range_default 
        version = self.dashboard['version'] if 'dashboard' in self.__dir__() else '1'

        buttonfit = Button(description='Fit',layout=Layout(width=command1_width[0]))
        buttonfit.on_click(self._on_Fit)
        buttonfit.style.button_color = self.command_button_color
        buttonplot = Button(description='Plot',layout=Layout(width=command1_width[5]))
        buttonplot.on_click(self._on_Plot)
        buttonplot.style.button_color = self.command_button_color
        RF_float = FloatText(
            value=0,
            description='RF',
            tooltip='Rot Frame\nFreq [MHz]',
            layout=Layout(width=command1_width[9]),
        )
        RF_float.style.description_width = '25%'

        widgets = [
            buttonfit,
            Label(value='FR', layout=Layout(width=command1_width[1])),
            Text(
                value=fit_range,
                tooltip='fit start,stop,pack',
                layout=Layout(width=command1_width[2]),
            ),
            Label(value='VS', layout=Layout(width=command1_width[3])),
            Text(
                value=version,
                tooltip='version label',
                layout=Layout(width=command1_width[4]),
            ),
            buttonplot,
            Dropdown(
                options=['Fit', 'Guess'],
                value='Fit',
                layout=Layout(width=command1_width[6]),
            ),
            Label(value='PR', layout=Layout(width=command1_width[7])),
            Text(
                value=fit_range,
                tooltip='srt,stp,pack\nsrt,stp0,pack0,stp,pack',
                layout=Layout(width=command1_width[8]),
            ),
            RF_float,
            self.csv_order,
        ]

        self.command_1.children = widgets          

    def build_model_editor_widgets(self):
        '''
        builds model [and glob] widgets, empty from NG_int, MN_text, or filled from self.dashboard (LF,LL)

        detects glob from self.NG_int > 0 (or 'globpardicts_guess' in self.dashboard)
        and assumes::

            either 
                self.dashboard is already loaded and valid 
                before calling build_model_editor_widgets, 
                tnen displays it in widgets
            or 
                builds empty widgets according to NG and MN acronym

        adds two columns of rows in ['global' box] 'model' box 
        '''

        from ipywidgets.widgets import HBox, VBox, Label, HTML, Text, Layout, Dropdown
        from mujpy.tools.tools import pardicts2widgets, comp2widgets, par2widgets, par2labels 
        from mujpy.tools.tools import _available_components_, add_step_limits
        
        #hashed = False
        #hspacer = Label(' ',layout={'width':'42%','height':'16pt'})
        #glotitle = Text(value='global parameters',disabled=True,layout={'width':'14%','height':'16pt'})
        #gbt_style = "<style>.gbt_input input { background-color:#FFDAB9 !important; }</style>"
        #glotitle.add_class('gbt_input')


        hspacer = Label(' ',layout={'width':'42%','height':'16pt'})
        modtitle = Text(value='model parameters',disabled=True,layout={'width':'14%','height':'16pt'}) 
        mod_style = "<style>.mod_input input { background-color:#DDC1B0 !important; }</style>"
        modtitle.add_class('mod_input')
        model_title = HBox([HTML(mod_style),hspacer,modtitle,hspacer])
        flags = ['~']
        if 'dashboard' in self.__dir__(): # 
            if 'globpardicts_guess' in self.dashboard:
                pardicts = self.dashboard['globpardicts_guess']
                self.command_0.children[0].value='global fit'
                self.NG_int.value = len(pardicts)
                hashed = '#' in [pardict['flag'] for pardict in pardicts]
                flags = ['~','!','#'] if hashed else flags 
            elif self.NG_int.value == 0:
                self.command_0.children[0].value='sequential fit'
                self.global_box.children = []
            else: # no 'globpardicts_guess' and NG>=1 (a change from sequential to global)
                if self.NG_int.value > 0:
                    pardicts = []
                    for kp in range(self.NG_int.value):
                        pardicts.append({'name':'','value':0.0,'flag':'~','error':0.001,'limits':[None,None],'positive_parity':False})

        else: # a fresh start on global
            if self.NG_int.value > 0:
                pardicts = []
                flags = ['~','!','#']
                for kp in range(self.NG_int.value):
                    pardicts.append({'name':'','value':0.0,'flag':'~','error':0.001,'limits':[None,None],'positive_parity':False})

      # skip this if fit is sequential
        glob = False
        if self.NG_int.value > 0: # 'globpardicts_guess' in self.dashboard: 
            glob = True
            flags = ['~','!','#']
            self.global_box.children, self._pardicts_observers = pardicts2widgets(
                                                pardicts,
                                                flags,
                                                self.NG_int.value,
                                                self._on_add_del_plot
                                                )
            # global_box = [global_title,HBox([VBox(left_column),VBox(right_column)])]
            #   pardict -> widgets:  kp name value flag error limits add_remove pospar
            # self._pardicts_observers are partial(self._on_add_del_plot,kp) returning kp as index
        if 'dashboard' in self.__dir__() and self.dashboard['model_guess']:
            model = self.dashboard['model_guess'] # list of components
            model_name = ''.join([component['name'] for component in model])
            self.MN_text.value = model_name 
       # MN_text calls _on_MN but  empty global_box and model_bosonly if self.dashboard does not exist  
        else:
            components = [self.MN_text.value[i:i + 2] for i in range(0, len(self.MN_text.value), 2)]
            model = [av for component in components for av in _available_components_() if component == av['name']] 
            for kc,compdict in enumerate(model): # kc is component index and npar its number of pardicts
                # add label
                compdict['label'] = str(kc)
                for pardict in compdict['pardicts']:
                    # add value
                   pardict['value'] = 0.0
                   pardict['flag'] = '=' if glob else '~'
        if self.NG_int.value==0:
            model = add_step_limits(model) # adds errors, limits, pospar 

        # now transfer model from either sources to the same dashed
        kp = self.NG_int.value
        left_column, right_column = [],[]
        labels = par2labels(model[0]['pardicts'][0]) # returna an HBox of labels for par2widges
            #for kc in range(0,len(model),2):
        for kc,compdict in enumerate(model):
            # unpack component [k]
            column = right_column if kc%2 else left_column
            column.append(comp2widgets(compdict,kc)) # returns an Hbox of component widgets
            for j,pardict in enumerate(compdict['pardicts']):
                if j==0: # first parameter, self.log labels
                    column.append(labels)
                #self.log('build_model_editor_widgets pardict["flag"] = {}'.format(pardict['flag']))
                column.append(par2widgets(pardict,kp,glob=glob,NG=self.NG_int.value)) # returns am HBox of parameter widgets
                kp += 1

        layout_column = Layout(width='50%')
        columns = [model_title,HBox([VBox(left_column,layout=layout_column), VBox(right_column,layout=layout_column)])]

        self.model_box.children = columns

    def build_dashboard_from_widgets(self):
        """
        reads dashed widget values and builds self.dashboard

        validates::

            widg2pardicts: 
                        no empty or duplicate names, 
                        no 3 consecutive values = 0
                        all values within their limits
            read_pardict_from_widgets: 
                        function math syntax, muvalid
                        0 <= get_indices < kmax (global AND sequential)
                        kmax = NG_int.value (global fits) 
        """

        from mujpy.tools.tools import _available_components_, read_pardict_from_widgets
        from mujpy.tools.tools import add_step_limits, widg2pardicts, ipyw_warning_dial, show_hide_tab

        glob = self.global_box.children 
        model = []
        components = [self.MN_text.value[i:i + 2] 
                      for i in range(0, len(self.MN_text.value), 2)
                      ]
        nparam = [len(av['pardicts']) 
                  for component in components 
                  for av in _available_components_() 
                  if component == av['name']
                  ] 
        left, right = (self.model_box.children[1].children[0], 
                       self.model_box.children[1].children[1]) 
        # list of two VBox, to be read, left and right columns

        self.dashboard = {}
        if glob:
            pardicts, kmax, error = widg2pardicts(self.global_box) # checks for empty names, too many zeros
            # must also check model for compatibility with suite
            if error: 
                title = 'Global parameters need checking' 
                overlay = ipyw_warning_dial(title = title,
                                                message = error)
                show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                return False
            self.dashboard['globpardicts_guess'] = pardicts

        kids = self.command_1.children
        self.dashboard['version'] = kids[4].value # (string)
        self.dashboard['fit_range'] = kids[2].value # (string)
        self.dashboard['offset'] = str(self.suite.offset)

        rowleft, rowright, ki = 0, 0, 0
        title = 'Function syntax or algebra error'
        for kc,npar in enumerate(nparam): # ks is component index and npar its number of parameters
            # skip (component+legend) and read npar rows
            # writes    name,  None, flag, [function] or function_multi if glob
            #           name, value, flag, [function] otherwise
            compdict = {'name':components[kc],'label':str(kc)}
            pardicts = [] # list of pardict
            if kc%2: # odd, right
                # see build_model_editor_widgets, component widgets:
                rowright += 2 # component and legend rows  
                val = []
                for kp in range(npar):
                    kmax = kmax if glob else ki
                    pardict = read_pardict_from_widgets(right.children[rowright],kmax,glob) # reads from widgets
                    if not isinstance(pardict,dict): # then pardict is an error message from muvalid, reasonably clear
                                                     # checks corrct algebra with a=0.3 -> p[k] for any digit k 
                        overlay = ipyw_warning_dial(title = title,
                                                    message = f'Right column model pardict requested {pardict}')
                        show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                        return False
                    val.append(pardict['value'])
                    pardicts.append(pardict) # returns a pardict
                    rowright += 1 # incremented only for odd kc
                    ki +=1 # internal dashed parameter index incremented always
                if not glob and any(
                        a == b == c == 0
                        for a, b, c in zip(val,val[1:],val[2:])
                        ): 
                        overlay = ipyw_warning_dial(title = "Set all model guess values?",
                                                    message = (
                             "\nDetected >=3 consecutive 0 guess values"
                             "\n(if it is OK, change any of them to 0.001)"))
                        show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                        return False
            else: # even, 0, 2, ... left
                rowleft += 2 # component and legend rows
                for kp in range(npar):
                    kmax = kmax if glob else ki
                    pardict = read_pardict_from_widgets(left.children[rowleft],kmax,glob)
                    if not isinstance(pardict,dict): # then pardict is an error message from muvalid, reasonably clear
                                                     # checks corrct algebra with a=0.3 -> p[k] for any digit
                        overlay = ipyw_warning_dial(title = title,
                                                    message = f'Left column model pardict requested {pardict}')
                        show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                        return False# is an erro message from read_pardict_from_widgets
                    pardicts.append(pardict) # returns a pardict
                    rowleft += 1 # incremented only for even kc
                    ki +=1 # internal dashed parameter index incremented always
            compdict['pardicts'] = pardicts
            model.append(compdict)
        if not glob:
            self.dashboard['model_guess'] = add_step_limits(model) # adds errors, limits, pospar 
        else:
            self.dashboard['model_guess'] = model
        return True

    def _on_fit_type(self,change):
        '''
        toggles False/True for NG disabledi/enabled and sets self.NG_int.value = 0/1
        '''

        if change['new'] == 'sequential fit':
            self.NG_int.value = 0
            self.NG_int.disabled = True
        else:
            self.NG_int.value = 1
            self.NG_int.disabled = False

    def _on_LL(self,change):
        '''
        Load Last dashed.json, if it exists
        '''

        import json
        import os
        from mujpy.tools.tools import check_dashboard_json

        file_json = self.suite.__fitpath__+'dashed.json'
        if file_json and os.path.isfile(file_json):
            with open(str(file_json),'r',encoding='utf-8') as f:
                self.dashboard = json.load(f) # copies json dict to self.dashboard
            ck = check_dashboard_json(self.dashboard) # returns '' if OK else error message string
            if ck:
                del self.dashboard
                self.log(ck+' typo in '+file_json)
                self.tab.selected_index = 2
                return
            if 'globpardicts_guess' not in self.dashboard and self.NG_int.value>0:
            # loaded a sequential fit, in case get rid of self.global_box
                self.NG_int.value = 0
                self.global_box.children = []
            self.log('Loaded model from {}'.format(file_json))
            if not self.command_1.children: 
                self.build_or_rebuild_commad_2ndrow()
            self.build_model_editor_widgets() # builds widgets for this model
        else:
            self.tab.selected_index = 2
            self.log(('>>>>>>>>>>>>>>>> file dashed.json deos not exist'
                   '\n                  press LF and choose a model'
                   '\n                  or build one fron the acronym'))
 
    def _on_LF(self,b):
        '''
        Choose fit model to load from ./fit/ folder
        '''

        from mujpy.tools.tools import check_dashboard_json 
        import json
        import os

        file_json = self.LF_button.value
        if file_json and os.path.isfile(file_json):
            if file_json[-4:]=='json':
                with open(str(file_json),'r',encoding='utf-8') as f:
                    self.dashboard = json.load(f) # copies json dict to self.dashboard
            ck = check_dashboard_json(self.dashboard)
            if ck:
                self.log(self.dashboard)
                self.log(ck+' typo in '+file_json)
                self.tab.selected_index = 2
                del self.dashboard
                return
            self.log('Loaded model from {}'.format(file_json))
            if 'globpardicts_guess' not in self.dashboard and self.NG_int.value>0:
            # loaded a sequential fit, in case get rid of self.global_box
                self.NG_int.value = 0
                self.global_box.children = []
            if not self.command_1.children:
                self.build_or_rebuild_commad_2ndrow()
            self.build_model_editor_widgets() # builds widgets for this model
        else:
            self.tab.selected_index = 2
            self.log('no valid json file was selected {}'.format(file_json))

    def _on_air(self,value):
        """callback for ipyw_radio_dial(self._radio,_on_air,title)

        input::

            value           is the component index

        output::
                
                        self methods
                            self._overlay.children[0].children[1] is self._radio 
                                                            with the radio mods

        sets self._overlay.layout.display = 'none', 

        calls self.add_remove() and self.build_model_editor_widgets 
        """
        
        self._overlay.layout.display = 'none' # "clears" the Dialogs tab
        self._radio.unobserve(self._on_air)
        if value is None: # output cancel, restore self._oldmodel
            self.MN_text.value = self._oldmodel
        else: # both single indices or selected by radio_dial
            self.add_remove(value) # knows self._radio, self._add, self._change_component
                              # adds/removes in self.dahshboard
            self.build_model_editor_widgets() # builds from self.dashboard
            self.__dict__.pop('fit',None) # semoves self.fit mufit instance if obtained with different model

    def add_remove(self, value):
        """
        adds index=value component, or removes it from self.dashboard["model_guess"]

        input::
        
            value   integer index
                        self.add dictates add or remove

        add by tools._available_components_ (["globpardicts_guess"] in self.dashboard)
        """

        from mujpy.tools.tools import _available_components_
        from copy import deepcopy as cp

        if self._add:
            component = cp(next(
                c for c in _available_components_()
                if c["name"] == self._change_component
            ))

            for p in component["pardicts"]:
                p["flag"] = (
                    "=" if "globpardicts_guess" in self.dashboard else "~"
                )

            self.dashboard["model_guess"].insert(value, component)
        else:
            del self.dashboard["model_guess"][value]

    def _on_MN(self,change):
        '''
        if model_box is empty adds third stage widgets else performs model_box limited edits 
        '''
    
        # command box, global box: VBox of rows (HBox)
        # model_box: HBox of two columns (VBox) of components (VBox) of rows, pardicts (HBox) of component widgets
        from mujpy.tools.tools import validmodel, find_model_difference
        from json import loads as str2lst
        from ipywidgets import Text, IntText, Layout, Button, HBox,  \
                               VBox, ToggleButtons, Label, FloatText
        from mujpy.tools.tools import ipyw_radio_dial, ipyw_warning_dial, ipyw_yes_no_dial, show_hide_tab
        model = self.MN_text.value.strip() # removes accidental lead & trail blanks

        if not model: # model cannot be empty
            overlay = ipyw_warning_dial(title = 'Empty model',
                                        message = 'acronym {} empty.\nSee About tab'.format(model))
            show_hide_tab(overlay,self.on_modal_display_change,self.tab)
            self.command_box.children[0].children[3].value=""
            return

        if not validmodel(model):
            overlay = ipyw_warning_dial(title = 'Wrong model syntax',
                                        message = 'acronym {} empty or with invalid components!\nSee About tab'.format(model))
            show_hide_tab(overlay,self.on_modal_display_change,self.tab)
            return
        
        if 'dashboard' in self.__dir__():
            if (self.NG_int.value > 1 and 
                'globpardicts_guess' in self.dashboard and 
                self.NG_int.value != len(self.dashboard['globpardicts_guess'])):
                overlay  = ipyw_warning_dial(title = 'NG, change global parameter number',
                                        message = "Add/Delete one at a time\nusing the +-/add/del dropdown\nin the 7-th columns.")
                show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                self.NG_int.value = len(self.dashboard['globpardicts_guess'])
                return
            self._oldmodel = ''.join([component['name'] for component in self.dashboard['model_guess']])               
        else: self._oldmodel = '' # means this is startup (or self.dashboard erased, re-startup)

        indices, self._add = find_model_difference(self._oldmodel,model) # returns [] as False, for complex and empty

        if not self._oldmodel: # startup
            self.build_or_rebuild_commad_2ndrow() # create command_box from scratch
            self.build_model_editor_widgets()  # always, if model and OK
            # self.fit does not exist yet
            return

        switching_to_global = (
            self.NG_int.value >= 1
            and not self.global_box.children
        )

        if switching_to_global and self.NG_int.value == 1:
            def answered(needs_more):
                if needs_more:
                    return
                self._continue_MN(model, indices)

            overlay = ipyw_yes_no_dial(
                title="Check!",
                message="Only NG=1 global parameter.\nDo you need more?",
                callback=answered,
            )
            show_hide_tab(
                overlay, self.on_modal_display_change, self.tab
            )
            return

        self._continue_MN(model, indices)            # both need to go through to self.build_

    def _continue_MN(self, model, indices):
        '''
        continue performing model_box limited edits 
        '''
 
        from mujpy.tools.tools import ipyw_yes_no_dial, show_hide_tab, ipyw_radio_dial
        from ipywidgets.widgets import RadioButtons, Layout

        switching_to_global = self.NG_int.value >= 1 and not self.global_box.children
        switching_to_sequential = self.NG_int.value == 0 and bool(self.global_box.children)

        # Apply defaults only when changing fitting mode.
        if switching_to_global or switching_to_sequential:
            flag = "=" if switching_to_global else "~"

            if switching_to_sequential:
                self.global_box.children = ()
                self.dashboard.pop("globpardicts_guess", None)

            for component in self.dashboard["model_guess"]:
                for pardict in component["pardicts"]:
                    pardict["flag"] = flag

                    if "function" in pardict:
                        pardict["function"] = ""

                    if "function_multi" in pardict:
                        pardict.pop("function_multi")
                        pardict["function"] = ""

        if indices is None:
            self.build_model_editor_widgets()
            self.__dict__.pop('fit',None) # removes self.fit mufit instance if obtained with different model
            return

        if isinstance(indices, list) and not indices:
            def answered(proceed):
                if not proceed:
                    self.MN_text.value = self._oldmodel
                    return

                self.dashboard["model_guess"] = []
                self.model_box.children = ()
                self.build_model_editor_widgets()
                self.__dict__.pop('fit',None) # semoves self.fit mufit instance if obtained with different model

            overlay = ipyw_yes_no_dial(
                                title="Complex model edit",
                                message=(
                                "You could edit one component at a time instead.\n"
                                f"Proceed with an empty {model}?"
                                ),
                                callback=answered,
                                )
            show_hide_tab(overlay, self.on_modal_display_change, self.tab)
            return

        # Place your now-working component-edit block here:
        elif indices: # really edit the dash
            k = indices[0] # single component or first index of component to add or remove 
            mod = model if self._add else self._oldmodel
            cc = [mod[i:i+2] for i in range(0, len(mod), 2)] # component names in self._oldmodel
            if self._add: # index[es] of new component in model
                self._change_component = model[2*k:2*k+2]
                indexed_old = ''.join(cc[:k])+''.join([cc[j]+str(j) for j in indices])+''.join(cc[indices[-1]+1:])
                title = 'Add {} at index {}'.format(self._change_component,indexed_old)
            else: # index[es] of self._oldmodel component to remove
                self._change_component = self._oldmodel[2*k:2*k+2]
                indexed_old = ''.join(cc[:k])+''.join([str(j)+cc[j] for j in indices])+''.join(cc[indices[-1]+1:])
                title = 'Choose which {} to remove from {}'.format(self._change_component,indexed_old)

        if len(indices) == 1:
            # no action to wait, remove directly and call

            self.add_remove(indices[0]) # knows self._radio, self._add, self._change_component
                              # adds/removes in self.dahshboard
            self.build_model_editor_widgets() # builds from self.dashboard
            self.__dict__.pop('fit',None) # removes self.fit mufit instance, obtained with different model
            #self._on_air(indices[0]) # no good it expects undefined self._overlay 
        else:
            self._radio = RadioButtons(
                                options=indices,
                                index=None,
                                layout=Layout(width="100%", margin="10px 0px"),
                                )
            self._overlay = ipyw_radio_dial(self._radio, self._on_air, title)
            show_hide_tab(self._overlay, self.on_modal_display_change, self.tab)

    def _on_RL(self,change):
        """Traps the text widget's 'Enter' press safely."""

        if isinstance(change, dict) and isinstance(change.get('new'), dict):
            return
        runlist = change['new'] if isinstance(change, dict) else change
        if not runlist:
            return
            
        # Call the core worker function directly
        self.execute_suite_processing(runlist)

    def execute_suite_processing(self,runlist):
        """
        decouples real callbacks, _on_RL and _on_button_RL, avoids nested GUI updates

        input::

            runlist shorthand
        """
        
        import os
        from mujpy.musuite import suite
        from mujpy.tools.tools import derun, get_title, get_gtotals, get_grouping 
        from mujpy.tools.tools import check_multigroup
        from mujpy.tools.tools import ipyw_warning_dial, ipyw_path_file_dial, show_hide_tab
        from numpy import all




        datafile = self.suite_box.children[2].children[2].value  # path Text value
        #self.log('runlist = {}'.format(runlist))

        numhis = 1000 if suite not in self.__dir__() else self.suite.numhis
        group = self.suite_box.children[1].children[1].value
        alpha = self.suite_box.children[1].children[2].value
        grp_c = check_multigroup(group,alpha,numhis)
        if isinstance(grp_c, str):
            overlay = ipyw_warning_dial(title = "Watch Group0 syntax",
                                        message = grp_c)
            show_hide_tab(overlay,self.on_modal_display_change,self.tab)
            return
        grp_calib = [grp_c]
        grp = self.suite_box.children[1].children[4].value
        alph = self.suite_box.children[1].children[5].value 
        if grp:
            # these are potentially a ;-separated multigroup strings
            groups = grp.split(';')
            alphas = alph.split(';')
            #for group, alpha in zip(groups,alphas):
            for group, alpha in zip(groups,alphas):
                grp_c = check_multigroup(group,alpha,numhis)
                if isinstance(grp_c, str):
                    overlay = ipyw_warning_dial(title = "Watch Groups ... syntax",
                                                message = grp_c)
                    show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                    return
                grp_calib.append(grp_c)

        offset = self.suite_box.children[1].children[8].value
        if datafile and os.path.isfile(datafile):
            if runlist: # shorthand
                runlst, errmsg = derun(runlist)
                runs_diff = False
                if errmsg is not None: # derun error, only syntax errors, no check if a run does not exist
                    string = f'************  E: Run list add syntax error? {errmsg}. You typed: {runlist}'
                    return string
                if "previous_runlist" in self.__dir__():
                    runprv, _  = derun(self.previous_runlist)
                    # compare runlists
                    rnew = {tuple(x) for x in runlst}
                    rold = {tuple(x) for x in runprv}
                    if rnew == rold:
                        if self.previous_grp_calib == grp_calib: # if not, runs_diff = False leads to a new suite
                            return # nothing to do, should not happen (perhaps a space was introduced?)
                    elif rnew > rold:
                        runs_diff = [x for x in runlst if tuple(x) not in rold] # this is list of lists and preserved order
                        add = True
                    else:
                        runs_diff = [x for x in runlst if tuple(x) not in rnew] # this is list of lists and preserved order
                        add = False
                    if runs_diff:
                        if add:
                            self.log(f'add {runs_diff}')
                            string = self.suite.append_runs(runs_diff) # watch, runlist_diff is a list of lists
                        else:
                            self.log(f'pop {runs_diff}')
                            string = self.suite.pop_runs(runs_diff) # watch, runlist_diff is a list of lists
                        if string: self.log(string)
                if not runs_diff: # aither standard route (no previous_runlist) or grp_calib changed 
                    self.suite = suite(datafile, 
                                   runlist, # passes checked shorthand
                                   grp_calib,
                                   offset, 
                                   'input setuppath not used',
                                   console=self.log,
                                   caller='mudashed',
                                   ) #startuppath is set in suite
                # self.log info
                if self.suite.return_string[0]=='*': # there is a message, display on dialogs
                    title = 'Suite warning' if self.suite.return_string[14]=='W' else 'Suite ERROR!'
                    overlay = ipyw_warning_dial(title = title,
                                                message = self.suite.return_string)
                    show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                if self.suite.loadfirst: # 
                    self._refresh_detector_selection()
                    self._refresh_data_plot_modes()                    # inserted the hold_trait_notification to preserve Windows:
                    with self.suite_box.hold_trait_notifications():
                        starttime_options = [' '.join(self.suite._the_runs_[k][0].get_timeStart_vector()) for k in range(self.suite.nruns)]
                        starttime_options.insert(0,'Run start times')
                        self.suite_box.children[0].children[0].options = starttime_options
                        self.suite_box.children[0].children[0].value = starttime_options[1]

                        stoptime_options = [' '.join(self.suite._the_runs_[k][0].get_timeStop_vector()) for k in range(self.suite.nruns)]
                        stoptime_options.insert(0,'Run stop times')
                        #self.log('nruns {}, SD_options = {}'.format(self.suite.nruns,starttime_options))
                        self.suite_box.children[0].children[1].options = stoptime_options
                        self.suite_box.children[0].children[1].value = stoptime_options[1]

                        title_options = [get_title(self.suite._the_runs_[k][0]) for k in range(self.suite.nruns)]
                        title_options.insert(0,'Titles')
                        self.suite_box.children[0].children[2].options = title_options
                        self.suite_box.children[0].children[2].value = title_options[1] 

                        comment_options = [self.suite._the_runs_[k][0].get_comment() for k in range(self.suite.nruns)]
                        comment_options.insert(0,'Comments')
                        self.suite_box.children[0].children[3].options = comment_options 
                        self.suite_box.children[0].children[3].value = comment_options[1]

                        totalcounts, groupcounts, nsbin, maxbin = get_gtotals(self.suite)
                        self.suite_box.children[0].children[4].value = nsbin
                        self.suite_box.children[0].children[5].value = maxbin 
                        goptions = ['Group counts']
                        toptions = ['Total counts']
                        runs,e = derun(runlist)
                        for runadd,groupcount,totalcount in zip(runs,groupcounts,totalcounts):
                            run = ','.join([run for run in runadd])
                            for k,gc in enumerate(groupcount):
                                counts = ': '+gc
                                goptions.append(run+'.'+str(k)+counts)
                            toptions.append(run+': '+totalcount)#[0])
                        
                        self.suite_box.children[1].children[6].options = goptions
                        self.suite_box.children[1].children[7].options = toptions
                        self.command_box.children[0].children = self.command_0.children
                        #self.LF_modal, self.LF_button =  ipyw_path_file_dial(
                        #        self.LF_button,self._on_LF,
                        #        path = self.suite.__fitpath__,
                        #        filter_pattern = ['*.json'],
                        #        title = '<b>1-click select</b>')
                        #self.LF_modal.layout.observe(self.on_modal_display_change, names = 'display')
                        self.previous_runlist = runlist
                        self.previous_grp_calib = grp_calib

            else:
                self.log('Please specify runlist')
                self.tab.selected_index = 2
        else:
            if os.path.isdir(datafile): 
                self.log((f'{datafile} is a directory, not a datafile.'
                           '\nForgot to select the prototype datafile?'
                           '\nPress DL'))
            else:
                self.log((f'{datafile} is not a valid path'
                        '\nclear the path field, press DL and navigate from there'))

            self.tab.selected_index = 2

    def _on_LG(self,b):
        """
        group dicts list file load 
        """

        import os
        from ast import literal_eval as aeval

        groupfile = self.LG_button.value
        if groupfile:
            with open(str(groupfile),"r",encoding='utf-8') as f:
                grp_calib = f.readline()
            groupshnd1 = None
            for kg, group in enumerate(aeval(grp_calib)):
                alpha = str(group['alpha'])
                groupshnd = group['forward']+'-'+group['backward']
                if kg == 0:
                    self.suite_box.children[1].children[1].value = groupshnd
                    self.suite_box.children[1].children[2].value = alpha
                elif kg == 1:
                    alpha1 = alpha
                    groupshnd1 = groupshnd
                else:
                    alpha1 += ';'+alpha
                    groupshnd1 += ';'+groupshnd
            if groupshnd1:
                grp_txt = self.suite_box.children[1].children[4]
                alpha_txt = self.suite_box.children[1].children[5]
                grp_txt.unobserve(self._on_multigroup,names='value')
                alpha_txt.unobserve(self._on_multigroup,names='value')
                grp_txt.value = groupshnd1
                alpha_txt.value = alpha1
                grp_txt.observe(self._on_multigroup,names='value')
                alpha_txt.observe(self._on_multigroup,names='value')
            else:
                grp_txt = self.suite_box.children[1].children[4]
                alpha_txt = self.suite_box.children[1].children[5]
                grp_txt.unobserve(self._on_multigroup,names='value')
                alpha_txt.unobserve(self._on_multigroup,names='value')
                grp_txt.value = '' 
                alpha_txt.value = ''
                grp_txt.observe(self._on_multigroup,names='value')
                alpha_txt.observe(self._on_multigroup,names='value')

    def on_modal_display_change(self,change):
        """
        switch tabs when change['new'] toggles 'flex' or 'none' 

        used by ipywidgets dialogs::
        
            tools.ipyw_path_file_dial
            tools.ipyw_radio_dial
            tools.ipyw_warning_dial
            tools.ipyw_yes_no_dial
        """

        if change['new'] == 'flex':
            self.tab.selected_index = 3  # Switch to Dialog tan
        elif change['new'] == 'none':
            self.tab.selected_index = 0  # Go back to Fit tab

    def _on_RL_button(self,b):
        """Directly triggers execution without resetting the widget text."""

        # Directly read the current value
        runlist = self.suite_box.children[2].children[5].value
        
        # Call the core worker function directly instead of mutating the widget value
        self.execute_suite_processing(runlist)

    def _on_DL(self,b):
        """ipyw selected prototype data file, written in path widget

        Attempt to allow creation of new subproject from here.
        Not fully convincing, rethink.
        """

        from os.path import join, dirname, isdir, isfile, samefile
        from os import mkdir, chdir, getcwd

        datafile = self.DL_button.value
        if datafile: # if it is empty the path_file dialog was cancelled
            self.path_value = datafile # is not the file was picked, so it exists
            if isfile(datafile):
                datapath = dirname(datafile)
            else: # dir
                datapath = datafile # a new datadir has been created
            # now correct suite __paths__ if different
            if not hasattr(self,'suite'): # no suite yet
                startuppath = dirname(datapath) # parent directory of datapath
                chdir(startuppath) # then suite will create the correct data, fit, csv, cache directories
                self.log(f'New startuppath is {getcwd()}')
                self.tab.selected_index = 2
            elif not samefile(datapath,self.suite.__datapath__): # suite exists 
                self.suite.__datapath__ = datapath
                fitdir = join(dirname(datapath),'fit')
                csvdir = join(dirname(datapath),'csv')
                cachedir = join(dirname(datapath),'cache')
                if not isdir(fitdir):
                    mkdir(fitdir)
                if not isdir(csvdir):
                    mkdir(csvdir)
                if not isdir(cachedir):
                    mkdir(cachedir)
                self.suite.__fitdir__ = fitdir
                self.suite.__csvdir__ = csvdir
                self.suite.__cachedir__ = cachedir
            self.suite_box.children[2].children[2].value = datafile 

    def _on_multigroup(self,change):
        """
        inserted text in "Groups ...", check syntax and warn to press RL again
        """

        from mujpy.tools.tools import check_multigroup, ipyw_warning_dial, show_hide_tab
        if change['owner'].tooltip[0] == 'f': # distinguishes 'Groups ...' from 'Group0'
            remind = True
            grp = change['new']
            alph = self.suite_box.children[1].children[5].value
        else:
            remind = False
            alph = change['new']
            grp = self.suite_box.children[1].children[4].value
        run_list = self.suite_box.children[2].children[5].value
        OK = len(grp.split(';'))==len(alph.split(';'))
        numhis = 1000 if "suite" not in self.__dir__() else self.suite.numhis
        if grp and run_list and OK:
            grp_c = check_multigroup(grp,alph,numhis) # syntax check 
            if isinstance(grp_c, str) and remind:
                overlay = ipyw_warning_dial(title = 'Warning, group syntax',
                                            message = grp_c)
                show_hide_tab(overlay,self.on_modal_display_change,self.tab)
                return
            overlay = ipyw_warning_dial(title = 'REMEMBER!',
                                        message = 'press RL to reload data!')
            show_hide_tab(overlay,self.on_modal_display_change,self.tab)

    def _on_fetch(self,change):
        """
        fetch PSI data like Zaher Salman's cgi-bin db search
        """

        """
        self.fetch_box = VBox([HBox([Dropdown(options=areas,
                                    description='instrument'
                                    value='GPS',
                                    layout=Layout(width='20%')),
                            Dropdown(options=years,
                                    description='year'
                                    value=current_yr,
                                    layout=Layout(width='20%')),
                            IntText(value = 1,
                                    description = 'Start run #',
                                    layout=Layout(width='20%')),
                            IntText(value = 2
                                    description = 'Stop run #',
                                    layout=Layout(width='20%')),
                                    fetch_button         
                                ]),
                      Textarea(value='',disabled=True,layout=Layout(width='900px',height='160px'))])
        """
        from mujpy.tools.tools import fetch_PSI_data, get_recent_files
        from pathlib import Path
        from os import mkdir, listdir
        area = self.fetch_box.children[0].children[0].value
        year = self.fetch_box.children[0].children[1].value
        run_start = self.fetch_box.children[0].children[2].value
        run_stop = self.fetch_box.children[0].children[3].value
        run_stop = run_stop if run_stop>=run_start else run_start
        datapath = Path(self.suite_box.children[2].children[2].value) # suite_bos [2][2] is path
        if datapath.is_file(): datapath = datapath.parent
        elif not datapath.exists(): datapath.parent.mkdir(parents=True, exist_ok=True) 
        self.log(datapath)
        error = fetch_PSI_data(year,area,run_start,run_stop,datapath)
        if error:
            self.fetch_box.children[1].value += 'Error searching PSI database\n {}'.format(error)
        else:
            fetch = get_recent_files(datapath)
            if fetch:
                string = 'Loaded {} files, from {} to {}'.format(run_stop-run_start+1,fetch[0],fetch[-1])
                if len(fetch) == 1: string = 'Loaded 1 file, {}'.format(fetch[0])
            else:
                string = 'Loaded 0 files in {}'.format(datapath)
            self.fetch_box.children[1].value = string

    def _csv_directory(self):
        from pathlib import Path

        suite = getattr(self, 'suite', None)
        folder = getattr(suite, '__csvpath__', None)

        return (
            Path(folder) if folder
            else Path(self.startuppath) / 'csv'
        )

    def _refresh_csv_selection(self):
        folder = self._csv_directory()
        available = folder.is_dir() and any(
            path.is_file() for path in folder.glob('*.csv')
        )

        self.csv_notice.layout.display = 'none' if available else ''
        self.csv_select_button.layout.display = '' if available else 'none'

#---------------------------
    def _on_csv_selected(self, button):
        """Read a CSV header and display fresh parameter selectors."""
        from csv import reader, Error
        from html import escape
        from re import sub

        if button is not None:  # Cancel button.
            return

        filename = self.csv_select_button.value

        def column_name(name):
            return sub(
                r'^\s*#?\d+(?:\.\s*|\s+)', '', name
            ).strip()

        try:
            with open(filename, newline='', encoding='utf-8-sig') as source:
                columns = next(reader(source), [])

            columns = [column.strip() for column in columns]

            if len(columns) < 5:
                raise ValueError('The CSV header needs at least five columns.')

            chi_index = next(
                (
                    k for k, name in enumerate(columns)
                    if column_name(name) == 'chi2_r'
                ),
                None,
            )
            if chi_index is None:
                raise ValueError('The CSV header has no chi2_r column.')

        except (OSError, UnicodeError, Error, ValueError) as exc:
            self.csv_file_label.value = escape(str(exc))
            self.plots_content.children = (self.csv_file_label,)
            return

        self.csv_path = filename
        self.csv_columns = columns

        # X: run, temperature, field, orientation.
        self.csv_x.options = [
            columns[k] for k in (0, 1, 3, 4)
        ]

        # Y: parameters and chi2_r, excluding standard deviations.
        y_options = [
            name for name in columns[5:chi_index + 1]
            if not column_name(name).startswith('e_')
        ]

        for selectors in self.csv_y_selectors:
            for selector in selectors:
                selector.options = y_options
                selector.value = ()

        self.csv_file_label.value = f'<b>CSV:</b> {escape(filename)}'
        self._on_csv_axes_change()

        self.plots_content.children = (
            self.csv_file_label,
            self.csv_axes_box,
            self.csv_plot_button,
            self.csv_plot_output,
        )

    def _clear_plot_controls(self):
        """Empty the shared area and discard previous CSV selections."""
        self.plots_content.children = ()
        self.csv_plot_output.clear_output()
        self.stacked_plot_output.clear_output()
        self.stacked_status.value = ''
        self.csv_file_label.value = ''
        self.csv_path = None

        for selectors in self.csv_y_selectors:
            for selector in selectors:
                selector.value = ()

        self.csv_plot_button.disabled = True
        self.csv_plot_shape = None

    def _on_csv_open(self, button):
        """Replace the previous controls with the CSV file dialog."""
        self._clear_plot_controls()
        self.data_plot_mode.value = 'idle'
        self.plots_content.children = (self.csv_modal,)

    def _on_data_plot_mode(self, change):
        mode = change['new']

        if mode not in ('stacked', 'detectors'):
            return

        self._clear_plot_controls()
        self.csv_modal.layout.display = 'none'

        if mode == 'stacked':
            self.plots_content.children = (self.stacked_controls,)
        else:
            self.plots_content.children = (self.detectors_controls,)

        self.data_plot_mode.value = 'idle'

    def _refresh_stacked_selection(self):
        """Populate the run selector after an actual successful fit."""
        options = []

        for krun, runs in enumerate(self.suite._the_runs_):
            run = runs[0]
            number = '+'.join(str(n) for n in self.suite.runs[krun])

            label = (
                f'Run {number}'
                f' | T: {run.get_temp()}'
                f' | B: {run.get_field()}'
                f' | Orient: {run.get_orient()}'
            )
            options.append((label, krun))

        self.stacked_runs.options = options
        self.stacked_runs.value = tuple(range(len(options)))
        self.stacked_range.value = f'0,{len(self.suite.time)},1'
        self._refresh_data_plot_modes()
        # self.data_plot_mode.disabled = not options
        group_options = [
            (
                f"Group {k + 1}: "
                f"{group['forward']} - {group['backward']}",
                k,
            )
            for k, group in enumerate(self.suite.groups)
        ]

        self.stacked_groups.options = group_options
        self.stacked_groups.value = tuple(range(len(group_options)))
        self.stacked_groups.layout.display = (
            '' if len(group_options) > 1 else 'none'
        )
#---------------------------
    def _csv_panel_shape(self):
        """Return the selected rectangular subplot shape."""
        occupied = {
            (row, column)
            for row, selectors in enumerate(self.csv_y_selectors)
            for column, selector in enumerate(selectors)
            if selector.value
        }

        if not occupied:
            raise ValueError('Select Y columns in at least one panel.')

        nrows = max(row for row, column in occupied) + 1
        ncols = max(column for row, column in occupied) + 1

        rectangle = {
            (row, column)
            for row in range(nrows)
            for column in range(ncols)
        }

        if occupied != rectangle:
            raise ValueError(
                'Fill a rectangle starting at the top-left panel, '
                'without empty panels inside it. Ctrl-click to deselect a parameter'
            )

        return nrows, ncols


    def _on_csv_axes_change(self, change=None):
        """Validate the selections and update the Plot button."""
        self.csv_plot_button.disabled = True
        self.csv_plot_shape = None

        try:
            shape = self._csv_panel_shape()
        except ValueError as exc:
            self.csv_layout_status.value = str(exc)
            return

        if self.csv_x.value is None:
            self.csv_layout_status.value = 'Select an X column.'
            return

        self.csv_plot_shape = shape
        self.csv_layout_status.value = f'{shape[0]} × {shape[1]} panels'
        self.csv_plot_button.disabled = False
    
    def _draw_csv_plot(self, filename, x_name, panels):
        """Create/update the CSV figure and return it to the dispatcher."""
        from mujpy.tools.plot import plot_csv_errorbars
        from html import escape

        try:
            self.csv_figure = plot_csv_errorbars(
                filename,
                x_name,
                panels,
                fig=getattr(self, 'csv_figure', None),
            )
        except Exception as exc:
            self.csv_layout_status.value = escape(f'Plot error: {exc}')
            raise

        self.csv_layout_status.value = 'Plot updated.'
        return self.csv_figure


    def _on_csv_plot(self, button):
        """Read the axis selections and request the plot."""
        from functools import partial
        from matplotlib import get_backend
        from matplotlib.pyplot import ioff
        from IPython.display import display
        from html import escape

        try:
            nrows, ncols = self._csv_panel_shape()

            panels = [
                [
                    self.csv_y_selectors[row][column].value
                    for column in range(ncols)
                ]
                for row in range(nrows)
            ]

            draw = partial(
                self._draw_csv_plot,
                self.csv_path,
                self.csv_x.value,
                panels,
            )

            dispatcher = getattr(self, '_qt_dispatcher', None)

            if dispatcher is not None:
                dispatcher.submit(draw)
            else:
                with ioff():
                    fig = draw()

                backend = get_backend().lower()
                is_widget = 'ipympl' in backend or backend == 'widget'

                self.csv_plot_output.clear_output(wait=True)
                with self.csv_plot_output:
                    display(fig.canvas if is_widget else fig)

        except Exception as exc:
            self.csv_layout_status.value = escape(f'Plot error: {exc}')

    def _draw_stacked_plot(self, the_fit, runs, groups, tup, offset):
        """Create/update the stacked figure and return it to the dispatcher."""
        from mujpy.tools.plot import plot_stacked_fits
        from html import escape

        try:
            self.stacked_figure = plot_stacked_fits(
                the_fit,
                runs,
                groups,
                tup,
                offset=offset,
                fig=getattr(self, 'stacked_figure', None),
            )
        except Exception as exc:
            self.stacked_status.value = escape(f'Plot error: {exc}')
            raise

        self.stacked_status.value = 'Plot updated.'
        return self.stacked_figure

    def _on_stacked_plot(self, button):
        """Read the selected runs, groups, range and displacement."""
        from functools import partial
        from html import escape
        from matplotlib import get_backend
        from matplotlib.pyplot import ioff
        from IPython.display import display

        try:
            fields = self.stacked_range.value.split(',')

            if len(fields) != 3:
                raise ValueError(
                    'Enter three integers: start,stop,pack.'
                )

            tup = tuple(int(field.strip()) for field in fields)
            runs = tuple(self.stacked_runs.value)
            groups = tuple(self.stacked_groups.value)

            if not runs or not groups:
                raise ValueError('Select at least one run and one group.')

            draw = partial(
                self._draw_stacked_plot,
                self.fit,
                runs,
                groups,
                tup,
                self.stacked_offset.value,
            )

            dispatcher = getattr(self, '_qt_dispatcher', None)

            if dispatcher is not None:
                dispatcher.submit(draw)
            else:
                with ioff():
                    fig = draw()

                backend = get_backend().lower()
                is_widget = 'ipympl' in backend or backend == 'widget'

                self.stacked_plot_output.clear_output(wait=True)

                with self.stacked_plot_output:
                    display(fig.canvas if is_widget else fig)

        except Exception as exc:
            self.stacked_status.value = escape(f'Plot error: {exc}')

    def _preview_selected_data(self, filename):
        """Load and display one dataset independently of the main fit."""
        import json
        from pathlib import Path
        from re import search
        from tempfile import TemporaryDirectory
        from matplotlib.pyplot import ioff
        from mujpy.musuite import suite
        from mujpy.mufit import mufit
        from mujpy.mufitplot import mufitplot

        # Preview settings, independent of the dashboard's suite/model.
        groups = self._groups_from_widgets()
        offset = self.suite_box.children[1].children[8].value

        # For filenames such as deltat_tdc_gps_0822.bin.
        result = search(r'(\d+)$', Path(filename).stem)
        if result is None:
            raise ValueError(
                f'Cannot extract the run number from {filename!r}'
            )
        run_number = str(int(result.group(1)))

        preview_suite = suite(
            filename,
            run_number,
            groups,
            offset,
            None,
            console = self.log,
        )

        stop = min(20000, len(preview_suite.time))
        pack = min(40, stop)
        plot_range = f'0,{stop},{pack}'

        dashboard = {
            'version': '1',
            'fit_range': plot_range,
            'offset': offset,
            'model_guess': [
                {
                    'name': 'bg',
                    'label': '0',
                    'pardicts': [
                        {
                            'name': name,
                            'value': 0.0,
                            'flag': '~',
                            'function': '',
                            'error': '0.001',
                            'limits': [None, None],
                        }
                        for name in ('A', 'σ')
                    ],
                },
            ],
        }

        dispatcher = getattr(self, '_qt_dispatcher', None)

        def draw():
            with TemporaryDirectory() as folder:
                dashboard_file = Path(folder) / 'preview.json'

                with dashboard_file.open('w', encoding='utf-8') as stream:
                    json.dump(dashboard, stream, indent=4)

                preview_fit = mufit(
                    preview_suite,
                    str(dashboard_file),
                    no_fit=True,
                )

                if preview_fit.abort_msg:
                    raise ValueError(
                        '\n'.join(preview_fit.abort_msg)
                    )

                preview_plot = mufitplot(
                    plot_range,
                    preview_fit,
                    plot_out=(
                        None if dispatcher is not None
                        else self.figure_box
                    ),
                )

                # Retain the plotting object so any animation stays alive.
                self._preview_plot = preview_plot

                return preview_plot.fig

        if dispatcher is not None:
            dispatcher.submit(draw)
        else:
            self.tab.selected_index = 2
            self.figure_box.clear_output(wait=True)

            with ioff():
                draw()

    def _groups_from_widgets(self):
        """Read the current detector groups and alphas."""
        widgets = self.suite_box.children[1].children

        group_texts = [widgets[1].value.strip()]
        alpha_texts = [widgets[2].value.strip()]

        extra_groups = widgets[4].value.strip()
        extra_alphas = widgets[5].value.strip()

        if extra_groups:
            group_texts.extend(extra_groups.split(';'))
            alpha_texts.extend(extra_alphas.split(';'))
        elif extra_alphas:
            raise ValueError('Additional alphas have no matching groups.')

        if len(group_texts) != len(alpha_texts):
            raise ValueError('Each detector group needs one alpha.')

        groups = []

        for group_text, alpha_text in zip(group_texts, alpha_texts):
            parts = group_text.split('-')

            if len(parts) != 2 or not all(part.strip() for part in parts):
                raise ValueError(
                    f'Expected forward-backward, got {group_text!r}.'
                )

            forward, backward = (part.strip() for part in parts)

            groups.append({
                'forward': forward,
                'backward': backward,
                'alpha': float(alpha_text.strip()),
            })

        return groups

    def _on_detectors_plot(self, button):
        from html import escape
        from numpy import asarray
        from IPython.display import display
        from matplotlib import get_backend
        from matplotlib.pyplot import ioff
        from mujpy.tools.plot import plot_detectors

        try:
            selected = tuple(self.detectors_runs.value)

            if not selected:
                raise ValueError('Select at least one run.')

            text = self.detectors_range.value.strip()
            bin_range = None

            if text:
                fields = text.split(',')

                if len(fields) != 2:
                    raise ValueError('Enter two integers: start,stop.')

                bin_range = tuple(int(field.strip()) for field in fields)

            suite = self.suite
            records = suite._detector_plot_data
            prompt_run = getattr(suite, '_detector_plot_run', None)
            series = []

            for krun in selected:
                runs = suite._the_runs_[krun]
                histograms = []

                for counter in range(len(records)):
                    histo = asarray(
                        runs[0].get_histo_vector(counter, 1),
                        dtype=float,
                    ).copy()

                    for run in runs[1:]:
                        histo += asarray(
                            run.get_histo_vector(counter, 1),
                            dtype=float,
                        )

                    histograms.append(histo)

                numbers = '+'.join(str(n) for n in suite.runs[krun])

                series.append({
                    'label': f'#{numbers}',
                    'histograms': histograms,
                    'show_fit': (
                        len(runs) == 1 and runs[0] is prompt_run
                    ),
                })

            title = 'Detector histograms:'

            def draw():
                try:
                    self.detectors_figure = plot_detectors(
                        records,
                        bin_range=bin_range,
                        title=title,
                        fig=getattr(self, 'detectors_figure', None),
                        series=series,
                    )
                except Exception as exc:
                    self.detectors_status.value = escape(
                        f'Plot error: {exc}'
                    )
                    raise

                self.detectors_status.value = 'Plot updated.'
                return self.detectors_figure

            dispatcher = getattr(self, '_qt_dispatcher', None)

            if dispatcher is not None:
                dispatcher.submit(draw)
            else:
                with ioff():
                    fig = draw()

                backend = get_backend().lower()
                is_widget = 'ipympl' in backend or backend == 'widget'

                self.detectors_plot_output.clear_output(wait=True)

                with self.detectors_plot_output:
                    display(fig.canvas if is_widget else fig)

        except Exception as exc:
            self.detectors_status.value = escape(f'Plot error: {exc}')

    def _refresh_data_plot_modes(self):

        options = [('Select the plot type', 'idle')]

        suite = getattr(self, 'suite', None)
        fit = getattr(self, 'fit', None)

        if getattr(suite, '_detector_plot_data', None):
            options.append(('Detectors plot', 'detectors'))

        fit_available = (
            fit is not None
            and getattr(fit, 'suite', None) is suite
            and fit.dofit
            and not fit.abort_msg
        )

        self.residues_fft_button.layout.display = (
            '' if fit_available else 'none'
        )

        if fit_available:
            options.append(
                ('Vertically stacked fit plots', 'stacked')
            )

        self.data_plot_mode.unobserve(
            self._on_data_plot_mode,
            names='value',
        )
        try:
            self.data_plot_mode.options = options
            self.data_plot_mode.value = 'idle'
            self.data_plot_mode.disabled = len(options) == 1
        finally:
            self.data_plot_mode.observe(
                self._on_data_plot_mode,
                names='value',
            )
    def _refresh_detector_selection(self):
        """Populate detector-plot choices after loading a suite."""
        options = []

        for krun, runs in enumerate(self.suite._the_runs_):
            run = runs[0]
            numbers = '+'.join(str(n) for n in self.suite.runs[krun])

            label = (
                f'Run {numbers}'
                f' | T: {run.get_temp()}'
                f' | B: {run.get_field()}'
                f' | Orient: {run.get_orient()}'
            )
            options.append((label, krun))

        self.detectors_runs.options = options
        self.detectors_runs.value = (0,) if options else ()

    def _on_residues_fft_selected(self, button):
        """Display FFT controls and populate the fitted-suite run choices."""
        options = []

        for krun, runs in enumerate(self.fit.suite._the_runs_):
            run = runs[0]
            numbers = '+'.join(
                str(n) for n in self.fit.suite.runs[krun]
            )

            label = (
                f'Run {numbers}'
                f' | T: {run.get_temp()}'
                f' | B: {run.get_field()}'
                f' | Orient: {run.get_orient()}'
            )
            options.append((label, krun))

        # Preserve selections when reopening controls for the same runs.
        if tuple(options) != tuple(self.residues_fft_runs.options):
            self.residues_fft_runs.options = options
            self.residues_fft_runs.value = (0,) if options else ()

        cache = getattr(self, '_residues_fft_cache', None)

        if cache is not None and cache['fit'] is not self.fit:
            self._residues_fft_cache = None
            self.residues_fft_output.clear_output()
            self.residues_fft_status.value = (
                'The fit changed. Press FFT to calculate its spectra.'
            )
        self._refresh_residues_fft_groups()
        self._clear_plot_controls()
        self.csv_modal.layout.display = 'none'
        self.data_plot_mode.value = 'idle'

        self.plots_content.children = (
            self.residues_fft_controls,
        )

    def _residues_fft_component_flags(self):
        """Read the component checkboxes in fitted-model order."""
        components = self.fit.dashboard['model_guess']
        acronym = ''.join(
            component['name'] for component in components
        )

        if self.MN_text.value.strip() != acronym:
            raise ValueError(
                'The model editor changed; fit that model first.'
            )

        positions = [0, 0]
        columns = self.model_box.children[1].children
        flags = []

        for k, component in enumerate(components):
            column = k % 2
            row = positions[column]

            checkbox = (
                columns[column]
                .children[row]
                .children[1]
                .children[5]
            )

            flags.append(
                False if component['name'] == 'al'
                else bool(checkbox.value)
            )

            positions[column] += len(component['pardicts']) + 2

        return tuple(flags)

    def _on_residues_fft_request(self, button):
        """Calculate a new FFT cache, then display it."""
        from html import escape
        from mujpy.tools.tools import calculate_residues_fft

        try:
            fit = getattr(self, 'fit', None)

            if (
                fit is None
                or not fit.dofit
                or fit.abort_msg
                or fit.suite is not self.suite
            ):
                raise ValueError(
                    'Perform a fit of the current suite first.'
                )

            flags = self._residues_fft_component_flags()

            self._residues_fft_cache = None
            self._residues_fft_cache = calculate_residues_fft(
                fit,
                tuple(range(fit.suite.nruns)),
                flags,
                self.residues_fft_lb.value,
            )

            self._redisplay_residues_fft()

        except Exception as exc:
            self.residues_fft_status.value = escape(
                f'FFT error: {exc}'
            )
            raise

    def _on_residues_fft_view_change(self, change):
        """Redisplay cached spectra when display selections change."""
        from html import escape

        if getattr(self, '_residues_fft_updating', False):
            return

        if getattr(self, '_residues_fft_cache', None) is None:
            return

        try:
            self._redisplay_residues_fft()
        except Exception as exc:
            self.residues_fft_status.value = escape(
                f'FFT error: {exc}'
            )
            raise

    def _on_residues_fft_inputs_change(self, change):
        """LB changes require another FFT-button click."""
        if getattr(self, '_residues_fft_cache', None) is not None:
            self.residues_fft_status.value = (
                'Inputs changed. Press FFT to update the cached spectra.'
            )

    def _redisplay_residues_fft(self):
        """Prepare the selected cached spectra and request drawing."""
        from functools import partial
        from html import escape
        from math import isfinite
        from IPython.display import display
        from matplotlib import get_backend
        from matplotlib.pyplot import ioff
        from mujpy.tools.tools import residues_fft_view

        cache = getattr(self, '_residues_fft_cache', None)

        if cache is None:
            return

        if cache['fit'] is not self.fit:
            raise ValueError(
                'The fit changed; press FFT to recalculate.'
            )

        if getattr(self, '_residues_fft_updating', False):
            return

        self._residues_fft_updating = True

        try:
            runs = tuple(self.residues_fft_runs.value)
            groups = tuple(self.residues_fft_groups.value)

            if not runs:
                raise ValueError('Select at least one run.')

            if not groups:
                raise ValueError('Select at least one group.')

            notices = []
            text = self.residues_fft_range.value.strip()
            nyquist = cache['nyquist']

            if not text:
                start, stop = 0.0, min(50.0, nyquist)

                notices.append(
                    'No frequency range supplied; '
                    f'using 0–{stop:.6g} MHz.'
                )
            else:
                fields = text.split(',')

                if len(fields) != 2:
                    raise ValueError(
                        'Frequency range requires two floats: start,stop.'
                    )

                start, stop = (
                    float(field.strip()) for field in fields
                )

                if (
                    not all(isfinite(x) for x in (start, stop))
                    or not 0 <= start < stop
                ):
                    raise ValueError(
                        'Frequency range must satisfy 0 <= start < stop.'
                    )

                if stop > nyquist:
                    stop = nyquist
                    notices.append(
                        'Stop frequency limited to Nyquist: '
                        f'{nyquist:.6g} MHz.'
                    )

            if start >= stop:
                raise ValueError(
                    'The range starts at or above Nyquist '
                    f'({nyquist:.6g} MHz).'
                )

            self.residues_fft_range.value = f'{start},{stop}'
            frequency_range = (start, stop)

            view = residues_fft_view(
                cache,
                frequency_range,
                self.residues_fft_amplitude.value,
            )

            # Cached rows are ordered by run, then group.
            ngroups = len(cache['fit'].suite.groups)

            rows = [
                k for k in range(len(cache['labels']))
                if cache['runs'][k // ngroups] in runs
                and k % ngroups in groups
            ]

            if not rows:
                raise ValueError(
                    'No cached spectra match the selected runs and groups.'
                )

            labels = [cache['labels'][k] for k in rows]

            view = {
                **view,
                'data': view['data'][rows],
                'model': view['model'][rows],
            }

            if view['warning']:
                notices.append(view['warning'])

            self.residues_fft_notice.value = (
                '<span style="color:#b06000;">'
                + escape(' '.join(notices))
                + '</span>'
                if notices else ''
            )

            pending = (
                self.residues_fft_lb.value != cache['lb']
                or self._residues_fft_component_flags() != cache['flags']
            )

            status = f'{len(labels)} spectra displayed.'

            if pending:
                status += (
                    ' Showing cached inputs; '
                    'press FFT to apply changes.'
                )

            draw = partial(
                self._draw_residues_fft,
                view,
                labels,
                cache['title'],
                frequency_range,
                status,
            )

            dispatcher = getattr(self, '_qt_dispatcher', None)

            if dispatcher is not None:
                dispatcher.submit(draw)
            else:
                with ioff():
                    fig = draw()

                backend = get_backend().lower()
                is_widget = 'ipympl' in backend or backend == 'widget'

                self.residues_fft_output.clear_output(wait=True)

                with self.residues_fft_output:
                    display(fig.canvas if is_widget else fig)

        finally:
            self._residues_fft_updating = False

    def _draw_residues_fft(
            self, view, labels, title, frequency_range, status):
        from html import escape
        from mujpy.tools.plot import plot_residues_fft

        try:
            self.residues_fft_figure = plot_residues_fft(
                view,
                labels,
                title,
                frequency_range,
                fig=getattr(self, 'residues_fft_figure', None),
            )
        except Exception as exc:
            self.residues_fft_status.value = escape(
                f'Plot error: {exc}'
            )
            raise

        self.residues_fft_status.value = escape(status)
        return self.residues_fft_figure

    def _on_residues_fft_inputs_change(self, change):
        """Runs and LB require another FFT-button click."""
        if getattr(self, '_residues_fft_cache', None) is not None:
            self.residues_fft_status.value = (
                'Inputs changed. Press FFT to update the cached spectra.'
            )

    def _redisplay_residues_fft(self):
        """Prepare a range/phase view, then request drawing."""
        from functools import partial
        from html import escape
        from math import isfinite
        from IPython.display import display
        from matplotlib import get_backend
        from matplotlib.pyplot import ioff
        from mujpy.tools.tools import residues_fft_view

        cache = getattr(self, '_residues_fft_cache', None)

        if cache is None:
            return

        if cache['fit'] is not self.fit:
            raise ValueError(
                'The fit changed; press FFT to recalculate.'
            )

        if getattr(self, '_residues_fft_updating', False):
            return

        self._residues_fft_updating = True

        try:
            notices = []
            text = self.residues_fft_range.value.strip()
            nyquist = cache['nyquist']

            if not text:
                start, stop = 0.0, min(50.0, nyquist)

                notices.append(
                    'No frequency range supplied; '
                    f'using 0–{stop:.6g} MHz.'
                )
            else:
                fields = text.split(',')

                if len(fields) != 2:
                    raise ValueError(
                        'Frequency range requires two floats: start,stop.'
                    )

                start, stop = (
                    float(field.strip()) for field in fields
                )

                if (
                    not all(isfinite(x) for x in (start, stop))
                    or not 0 <= start < stop
                ):
                    raise ValueError(
                        'Frequency range must satisfy 0 <= start < stop.'
                    )

                if stop > nyquist:
                    stop = nyquist
                    notices.append(
                        'Stop frequency limited to Nyquist: '
                        f'{nyquist:.6g} MHz.'
                    )

            if start >= stop:
                raise ValueError(
                    'The range starts at or above Nyquist '
                    f'({nyquist:.6g} MHz).'
                )

            self.residues_fft_range.value = f'{start},{stop}'
            frequency_range = (start, stop)

            view = residues_fft_view(
                cache,
                frequency_range,
                self.residues_fft_amplitude.value,
            )

            groups = tuple(self.residues_fft_groups.value)

            if not groups:
                raise ValueError('Select at least one group.')

            ngroups = len(cache['fit'].suite.groups)

            # Cached rows are ordered by run, then group.
            rows = [
                k for k in range(len(cache['labels']))
                if k % ngroups in groups
            ]

            labels = [cache['labels'][k] for k in rows]

            view = {
                **view,
                'data': view['data'][rows],
                'model': view['model'][rows],
            }

            if view['warning']:
                notices.append(view['warning'])

            self.residues_fft_notice.value = (
                '<span style="color:#b06000;">'
                + escape(' '.join(notices))
                + '</span>'
                if notices else ''
            )

            pending = (
                tuple(self.residues_fft_runs.value) != cache['runs']
                or self.residues_fft_lb.value != cache['lb']
                or self._residues_fft_component_flags() != cache['flags']
            )

            status = f'{len(labels)} spectra displayed.'

            if pending:
                status += (
                    ' Showing cached inputs; '
                    'press FFT to apply changes.'
                )

            draw = partial(
                self._draw_residues_fft,
                view,
                labels,
                cache['title'],
                frequency_range,
                status,
            )

            dispatcher = getattr(self, '_qt_dispatcher', None)

            if dispatcher is not None:
                dispatcher.submit(draw)
            else:
                with ioff():
                    fig = draw()

                backend = get_backend().lower()
                is_widget = 'ipympl' in backend or backend == 'widget'

                self.residues_fft_output.clear_output(wait=True)

                with self.residues_fft_output:
                    display(fig.canvas if is_widget else fig)

        finally:
            self._residues_fft_updating = False

    def _draw_residues_fft(
            self, view, labels, title, frequency_range, status):
        from html import escape
        from mujpy.tools.plot import plot_residues_fft

        try:
            self.residues_fft_figure = plot_residues_fft(
                view,
                labels,
                title,
                frequency_range,
                fig=getattr(self, 'residues_fft_figure', None),
            )
        except Exception as exc:
            self.residues_fft_status.value = escape(
                f'Plot error: {exc}'
            )
            raise

        self.residues_fft_status.value = escape(status)
        return self.residues_fft_figure

    def _refresh_residues_fft_groups(self):
        groups = self.fit.suite.groups

        options = [
            (
                f"Group {k + 1}: "
                f"{group['forward']} - {group['backward']}",
                k,
            )
            for k, group in enumerate(groups)
        ]

        self.residues_fft_groups.unobserve(
            self._on_residues_fft_view_change,
            names='value',
        )
        try:
            if tuple(options) != tuple(self.residues_fft_groups.options):
                self.residues_fft_groups.options = options
                self.residues_fft_groups.value = tuple(range(len(groups)))

            self.residues_fft_groups.layout.display = (
                '' if len(groups) > 1 else 'none'
            )
        finally:
            self.residues_fft_groups.observe(
                self._on_residues_fft_view_change,
                names='value',
            )

    def board(self):
        '''
        gui entry point, draws the gui editor in 3 stages: suite, model selection, editor

        each stage a new box is added to the gui::

            1 - suite box input and information
            2 - command box
                model selection (either file load LF/LL or acronym driven)
            3 - add actions to command box (Fit,Plot,FFT,Ranges ...) and
                [editor of global parameters]
                editor of model component parameters
        '''

        from ipywidgets.widgets import Output, ToggleButtons, Button, Label, Layout, Text, IntText
        from ipywidgets.widgets import Dropdown, FloatText, HBox, VBox, HTML, Box, Image, Textarea
        from ipywidgets.widgets import Tab, SelectMultiple, GridBox

        from mujpy.musuite import suite
        from mujpy._version import __version__ as version
        from mujpy.tools.tools import _available_components_, ipyw_path_file_dial, ValueButton
        from datetime import datetime
        import os
        from importlib import resources

        ##################################################################################################
        # Use from scratch
        # Three stages and four boxes, suite, command_, global_ and method_ box
        # first suite box, musuite is instantiated by a run list change [press Enter]
        # second first row of command box,
        # ToggleButtons select sequential/global fit 
        # IntText number of global parameter(NG) [default 0, disabled=True], update before 
        #   - ToggleButton.on_click toggles NG=1, disable=False
        # MN_text select model acronym [press Enter], LL load last fit/dashed.json, LF selects fit/*.json  
        #   - MN, LL, LF triggers third where
        #     self.build_or_rebuild_commad_2ndrow() self.build_model_editor_widgets() build model_box, global_box children for all three cases
        # [widgets with tooltips, some actions preceeded by two letter label]
        ###################################################################################################
   
                        
                

##########################
# initiate gui first stage
##########################   
        """
        tabs Fit Log Dialogs Plots About
        info [SD] Text^ [PD] Text^ [TT] Text^ [CM] Text^ [NS] Text^ [MB] Text^ 
             [3]  15    [3]  15         20         20         10         10    tot 90
             [GR] Text α FloatText [GR] Text α FloatText
                  16   3  16            16   3  16        tot 70
             [#]  Path Text DLButton Run List Text* OF IntText  
             [8]  5    24   10       10       16    3  10       tot 78

        self.suite_box [^ disabled, Buttons all on_click, * observe]
        """
        
        box_layout = Layout(width=self.mudashed_width,border='1px solid CadetBlue')

        info_width = ['16%','16%','27%','27%','6%','8%']
        SD_drop = Dropdown(options = ['Run start times'], value='Run start times',
                        layout = Layout(width=info_width[0]),
                        tooltip = 'run start times',
                           )# this is not disabled = True, but has no observe
        SD_drop.add_class("custom-grey-dropdown") #  and is color gray
        PD_drop = Dropdown(options = ['Run stop times'], value='Run stop times',
                        layout = Layout(width=info_width[1]),
                        tooltip = 'run stop time')
        PD_drop.add_class("custom-grey-dropdown") #  and is color gray
        TL_drop = Dropdown(options = ['Titles'], value='Titles',
                        layout = Layout(width=info_width[2]),
                        tooltip = 'titles')
        TL_drop.add_class("custom-grey-dropdown") #  and is color gray
        CM_drop = Dropdown(options = ['Comments'], value='Comments',
                        layout = Layout(width=info_width[3]),
                        tooltip = 'comments')
        CM_drop.add_class("custom-grey-dropdown") #  and is color gray
        NS_text = Text(value='',
                        layout = Layout(width=info_width[4]),
                        tooltip = 'ns/bin',
                        disabled = True)
        MB_text = Text(value='0',
                          layout=Layout(width=info_width[5]),
                          tooltip='max bins',disabled = True)

        suite_info = HBox([
                       SD_drop,
                       PD_drop,
                       TL_drop,
                       CM_drop,
                       NS_text,
                       MB_text
                       ])

        groups_width=['7%','15%','7%','18%','14%','10%']
        GR_label = [Label('Group 0:',layout=Layout(width=groups_width[0])),
                    Label('Groups ...:',layout=Layout(width=groups_width[0]))]
        GR_text =  [Text(value='3-4',layout=Layout(width=groups_width[1]),tooltip = '3-4\n2,3-4,1\n[fwd-bwd]'),
                    Text(value='',placeholder='option, or LG',continuous_update=False,layout=Layout(width=groups_width[1]),tooltip = 'fw1-bw1;fw2-bw2')]
        GR_text[1].observe(self._on_multigroup,names='value')
        alpha_text = [Text(value='1.0',layout=Layout(width=groups_width[2]),tooltip = 'group α'),
                      Text(value='1.0',continuous_update=False,layout=Layout(width=groups_width[2]),tooltip = 'group α')]
        alpha_text[1].observe(self._on_multigroup,names='value')
        GT_dropdown = Dropdown(value = 'Group counts',
                               options = ['Group counts','Run: 0, 0'],
                               #disabled = True,
                               layout = Layout(width=groups_width[3]))
        TO_dropdown = Dropdown(value = 'Total counts',
                               options = ['Total counts','Run: 0'],
                               layout = Layout(width=groups_width[4]))
        value = 20 if self.facility == 'PSI' else 7
        OF_inttext = IntText(value = value,
                             description = 'OF',
                             layout = Layout(width=groups_width[5]),
                             tooltip = 'first good bin')
        OF_inttext.style.description_width = '30%'


        #GT_text = [Text(value='0',layout=Layout(width=groups_width[3]),tooltip='Group total',disabled = True),
        #           Text(value='0',layout=Layout(width=groups_width[7]),tooltip='Group total',disabled = True)]

        suite_groups = HBox([
                            GR_label[0],
                            GR_text[0],
                            alpha_text[0],
                            GR_label[1],
                            GR_text[1],
                            alpha_text[1],
                            GT_dropdown,
                            TO_dropdown,
                            OF_inttext
                            ])
 
        runs_width = ['7%','4%','54%','5%','16%']
        grouppath = self.startuppath+os.path.sep+'groups'+os.path.sep
        self.LG_button = ValueButton(description='LG',
                           tooltip = 'Groups file selection',
                           layout = Layout(width=runs_width[0]))
        LG_modal, self.LG_button = ipyw_path_file_dial(
                self.LG_button,self._on_LG,
                path = grouppath,
                filter_pattern = '*.grp',
                title = '<b>1-click select</b>')
        LG_modal.layout.observe(self.on_modal_display_change, names = 'display')
        LG_modal.layout.width='100%'

        self.LG_button.style.button_color = self.suite_button_color
        
        self.path_value = (
                self.data_dir if self.test 
                else os.path.join(self.startuppath,'data') if not hasattr(self,'suite')
                else self.suite.__datapath__
                )
        path_text = Text(value = self.path_value,
                            placeholder = 'to proto-data-file (enables DL)', 
                            tooltip = 'path to proto-run/n(from start path\nor absolute',
                            layout = Layout(width=runs_width[2]),
                            continuous_update = False)
        self.DL_button = ValueButton(description='DL',
                           tooltip = 'Data file selection',
                           layout = Layout(width=runs_width[0]))
        DL_modal, self.DL_button = ipyw_path_file_dial(
            self.DL_button,
            self._on_DL,
            path=lambda: self.path_value,
            filter_pattern=['*.bin', '*.root', '*.mdu', '*.nxs'],
            title='<b>1-click select:</b>',
            preview_callback=self._preview_selected_data,
        )
        DL_modal.layout.observe(self.on_modal_display_change, names = 'display') # this observes when the dialog display = 'none' again       

        #if self.test:
        #    RL_value = '822' if self.test=='GPS' else '3561' if self.test=='LEM' else '126645'
        #else:
        RL_value = ''
        RL_text = Text(value=RL_value,
                       placeholder='run #s, Enter or RL',
                       tooltip='e.g. 822\nor 822,823:827:-1\nor 822:+824,825:830',
                      layout=Layout(width=runs_width[4]),
                      continuous_update = False)
        RL_text.observe(self._on_RL,names='value')
        RL_button = Button(description='RL',
                           tooltip = 'Load run list',
                           layout = Layout(width=runs_width[0]))
        RL_button.on_click(self._on_RL_button)
        RL_button.style.button_color = self.suite_button_color

        suite_runs = HBox([
                        self.LG_button,
                        Label(value='path',
                            layout=Layout(width=runs_width[1])),
                        path_text,
                        self.DL_button,
                        Label(value='run list',
                              layout=Layout(width=runs_width[3])),
                        RL_text,
                        #Label(value='OF',
                        #      layout = Layout(width=runs_width[5]),tooltip = 'first good bin'),
                        RL_button
                        ])
                            
        self.suite_box = VBox([suite_info,suite_groups,suite_runs],layout=Layout(width=self.mudashed_width,border='1.5px solid DarkGoldenrod'))
        
        custom_css = """
                      <style>  
                        .jp-OutputArea-output pre { white-space: pre !important; }
                        .container { width:100% !important; }
                        /* background and text color for unselected ToggleButtons */
                        .widget-toggle-button {
                            background-color: #b5d6d0;
                            color: #888888 ;
                        }

                        /* background and text color for SELECTED ToggleButtons (active) */
                        .widget-toggle-button.mod-active {
                            background-color: #97b3ae;
                            color: #000000;
                            border-color: #4b5957 ;
                        }           
                        /* SD_ PD_ TL_ CM_ dropdown in suite_info */
                        .custom-grey-dropdown select option {
                            color: grey !important;
                        } 
                        .no-combo-arrow input::-webkit-calendar-picker-indicator {
                            display: none !important;
                        }

                    </style>
                    """
        
        # 2. Inietta il CSS nel notebook tramite un widget HTMLi
        css_widget = HTML(value=custom_css)
        with self._gui_output:
            display(css_widget)
        command_width = ['38%','18%','10%','12%','7%','7%']
        self.figure_box = Output(layout=Layout(width='100%',height='410px'))# width='900px'
        self.board_box = Output(layout=Layout(width='100%',height='650px',overflow_y='auto'))
        self._log_scroll_class = f"mujpy-log-{self.board_box.model_id}" # needed for controlling scoll
        self.board_box.add_class(self._log_scroll_class) # for scroll
        self.board_box.layout.overflow = "auto" # for scroll
        self.logtab_box = HBox([self.board_box,self.figure_box])
        fit_type = ToggleButtons(options = ['sequential fit','global fit'],
                                 value = 'sequential fit',
                                 tooltips = ['A1 A20 B1 B20\nsingle asymmetry fit','A21 B21 C1 C2\nmulti-asymmetry fit'],
                                 layout = Layout(width=command_width[0]))
        fit_type.observe(self._on_fit_type,names='value')
        fit_type.style.description_width='0%'

        self.NG_int = IntText(value = 0,description='global parameters',
                        tooltip = 'parameters number',
                        layout = Layout(width=command_width[1],height=self.textheight),
                        disabled = True)
        self.NG_int.style.description_width = '58%'

        MN_label = Label(value='model acronym',layout=Layout(width=command_width[2]))
        self.MN_text = Text(value = '',
                            placeholder = 'e.g. almg + LM',
                            tooltip ='(LM opens/updates editor)',
                            layout = Layout(width=command_width[3],height=self.textheight),
                            continuous_update=False) # requires CR
        #self.MN_text.observe(self._on_MN,names='value')

        LM_button = Button(description = 'LM',
                           tooltip = 'Edit/update model\nfrom acronym',
                           layout = Layout(width=command_width[4]))
        LM_button.style.button_color = self.command_button_color
        LM_button.on_click(self._on_MN)
        LL_button = Button(description = 'LL',
                           tooltip = 'Load last model\nif exists',
                           layout = Layout(width=command_width[4]))
        LL_button.style.button_color = self.command_button_color
        LL_button.on_click(self._on_LL)
        
        fit_path = os.path.join(self.startuppath,'fit') if 'suite' not in self.__dir__() else self.suite.__fitpath__
        self.LF_button = ValueButton(description = 'LF',
                           tooltip = 'Load fit file',
                           layout = Layout(width=command_width[5]))
        self.LF_button.style.button_color = self.command_button_color
        self.LF_modal, self.LF_button =  ipyw_path_file_dial(
                self.LF_button,self._on_LF,
                path = fit_path,
                filter_pattern = ['*.json'],
                title = '<b>1-click select</b>')
        self.LF_modal.layout.observe(self.on_modal_display_change, names = 'display')

        board_width='930px'
        command_0 = HBox([]) # for initial gui, empty command
        self.command_1 = HBox([],layout={'width':'100%'})#self.mudashed_width}) # initial gui, empty command
        self.csv_order = Dropdown(
            description='csv order',
            options=[
                'Run #',
                'Temperature',
                'B title field',
                'Orientation',
            ],
            value='Run #',
            layout=Layout(width='240px', height='16pt'),
            style={'description_width': '65px'},
        )
        self.command_box = VBox([command_0,self.command_1],layout=box_layout) # initial gui, empty command

        # the next command box will contain self.command_0
        self.command_0 = HBox([fit_type,self.NG_int,MN_label,self.MN_text,LM_button,LL_button,self.LF_button],layout={'width':'100%'})#layout={'width':self.mudashed_width})
        self.global_box = VBox([],layout={'width':'100%','border':'1px solid Coral'})#})layout=Layout(width=self.mudashed_width
        #self.global_box.add_class("global_box_style",layout=layout)
        self.model_box = VBox([],layout={'width':self.mudashed_width,'border':'1px solid RosyBrown'})#layout=Layout(width=self.mudashed_width, # filled with neft and right columns
        #self.model_box.add_class("model_box_style",layout=layout)
        dash = VBox([self.suite_box,
                     self.command_box,
                     self.global_box,
                     self.model_box],
                    layout={'width':self.mudashed_width,'border':self.model_button_color}) # 'width':board_width
        #panels = HBox([dash,VBox([self.figure_box,self.board_box])],layout={'width':'100%'})
        dash.add_class("inter-font-container")
        #now = datetime.now()
        #dt_string = now.strftime("%d/%m/%Y %H:%M:%S")
        areas = ['LEM','GPS','LTF','VMS','Dolly','GPD','HAL','FLAME']
        current_yr = datetime.today().strftime("%Y")
        years = [str(yr) for yr in range(2003,int(current_yr)+1)]
        fetch_button = Button(description = 'Fetch from PSI',
                                        layout=Layout(width='20%'))
        fetch_button.on_click(self._on_fetch)
        fetch_button.style.button_color = self.suite_button_color
        self.fetch_box = VBox([HBox([Dropdown(options=areas,
                                       description='instrument',
                                        value='GPS',
                                        layout=Layout(width='20%')),
                                Dropdown(options=years,
                                        description='year',
                                        value=current_yr,
                                        layout=Layout(width='20%')),
                                IntText(value = 1,
                                        description = 'start run',
                                        layout=Layout(width='20%')),
                                IntText(value = 0,
                                        description = 'stop run',
                                        tooltip = '0 is start run only',
                                        layout=Layout(width='20%')),
                                        fetch_button         
                                    ]),
                          Textarea(value='Here you may fetch PSI data files.\nAlready have them? Click on Fit tab and selected data/ path',disabled=True,layout=Layout(width='900px',height='160px'))])

        # CSV parameter selectors.
        self.csv_path = None
        self.csv_columns = []

        self.csv_x = Dropdown(
            description='X:',
            options=[],
            layout=Layout(width='300px'),
        )

        self.csv_y_selectors = []
        panel_boxes = []

        for row in range(3):
            selectors = []

            for column in range(2):
                selector = SelectMultiple(
                    options=[],
                    rows=5,
                    layout=Layout(width='100%'),
                )
                selectors.append(selector)

                panel_boxes.append(VBox([
                    HTML(value=f'<b>Panel {row + 1}, {column + 1}</b>'),
                    selector,
                ]))

            self.csv_y_selectors.append(selectors)

        self.csv_y_grid = GridBox(
            children=panel_boxes,
            layout=Layout(
                grid_template_columns='repeat(2, 1fr)',
                grid_gap='10px',
                width='100%',
            ),
        )

        self.csv_layout_status = HTML()
        self.csv_file_label = HTML()

        self.csv_axes_box = VBox(
            [
                self.csv_x,
                self.csv_y_grid,
                self.csv_layout_status,
            ],
            layout=Layout(width='100%'),
        )

        self.csv_plot_button = Button(
            description='Plot',
            disabled=True,
        )
        self.csv_plot_button.on_click(self._on_csv_plot)

        self.csv_plot_output = Output(
            layout=Layout(width='100%'),
        )

        # Register observers after all CSV controls exist.
        self.csv_x.observe(self._on_csv_axes_change, names='value')

        for selectors in self.csv_y_selectors:
            for selector in selectors:
                selector.observe(
                    self._on_csv_axes_change,
                    names='value',
                )

        self.csv_notice = HTML(
            value=(
                'Selection will be available after successful '
                'sequential or global fits have been performed.'
            )
        )

        self.csv_select_button = ValueButton(
            description='Parameter plots from CSV',
            tooltip='Select a CSV file from the csv folder',
            layout=Layout(width='180px'),
        )

        self.csv_modal, self.csv_select_button = ipyw_path_file_dial(
            self.csv_select_button,
            self._on_csv_selected,
            path=lambda: self._csv_directory(),
            filter_pattern=['*.csv'],
            title='<b>Select CSV:</b>',
        )

        # Fit-data controls: enabled after an actual fit.
        self.data_plot_mode = Dropdown(
            options=[('Select the plot type', 'idle')],
            value='idle',
            disabled=True,
            layout=Layout(width='300px'),
        )
        self.data_plot_mode.observe(
            self._on_data_plot_mode,
            names='value',
        )
        self.stacked_runs = SelectMultiple(
            description='Runs:',
            options=[],
            rows=8,
            layout=Layout(width='100%'),
            style={'description_width': '60px'},
        )

        self.stacked_groups = SelectMultiple(
            description='Groups:',
            options=[],
            rows=4,
            layout=Layout(width='100%', display='none'),
            style={'description_width': '60px'},
        )

        self.stacked_offset = FloatText(
            description='Y offset:',
            value=0.1,
            layout=Layout(width='220px'),
        )

        self.stacked_range = Text(
            description='Plot range:',
            placeholder='start,stop,pack',
            layout=Layout(width='300px'),
        )

        self.stacked_plot_button = Button(description='Plot')
        self.stacked_plot_button.on_click(self._on_stacked_plot)

        self.stacked_status = HTML()
        self.stacked_plot_output = Output(
            layout=Layout(width='100%'),
        )

        self.stacked_controls = VBox(
            [
                self.stacked_runs,
                self.stacked_groups,
                HBox([
                    self.stacked_offset,
                    self.stacked_range,
                ]),
                self.stacked_plot_button,
                self.stacked_status,
                self.stacked_plot_output,
            ],
            layout=Layout(width='100%'),
        )

        self.detectors_plot_button = Button(description='Plot')
        self.detectors_plot_button.on_click(self._on_detectors_plot)

        self.detectors_range = Text(
            description='Bin range:',
            placeholder='start,stop — blank uses prompt windows',
            layout=Layout(width='480px'),
        )

        self.detectors_runs = SelectMultiple(
            description='Runs:',
            options=[],
            rows=6,
            layout=Layout(width='100%'),
            style={'description_width': '60px'},
        )

        self.detectors_status = HTML()
        self.detectors_plot_output = Output(
            layout=Layout(width='100%'),
        )

        self.detectors_controls = VBox(
            [
                self.detectors_runs,
                HBox([
                    self.detectors_range,
                    self.detectors_plot_button,
                ]),
                self.detectors_status,
                self.detectors_plot_output,
            ],
            layout=Layout(width='100%'),
        )
        self.residues_fft_button = Button(
            description='Residues FFT',
            layout=Layout(width='160px', display='none'),
        )
        self.residues_fft_button.on_click(
            self._on_residues_fft_selected
        )

        self.residues_fft_range = Text(
            description='Frequency range:',
            placeholder='start,stop [MHz]',
            layout=Layout(width='340px'),
            style={'description_width': '120px'},
        )

        self.residues_fft_lb = FloatText(
            description='LB [MHz]:',
            value=0.3,
            tooltip='Spectral parameter for the antialiasing filter',
            layout=Layout(width='210px'),
            style={'description_width': '80px'},
        )

        self.residues_fft_amplitude = Dropdown(
            description='Spectrum:',
            options=[
                ('Real amplitude', 'real'),
                ('Imaginary amplitude', 'imag'),
                ('Power', 'power'),
            ],
            value='real',
            layout=Layout(width='290px'),
            style={'description_width': '80px'},
        )

        self.residues_fft_runs = SelectMultiple(
            description='Runs:',
            options=[],
            rows=5,
            layout=Layout(width='580px'),
            style={'description_width': '60px'},
        )

        self.residues_fft_plot_button = Button(
            description='FFT',
            layout=Layout(width='100px'),
        )
        self.residues_fft_plot_button.on_click(
            self._on_residues_fft_request
        )

        self.residues_fft_notice = HTML()
        self.residues_fft_status = HTML()
        self.residues_fft_output = Output(
            layout=Layout(width='100%'),
        )

        self.residues_fft_groups = SelectMultiple(
            description='Groups:',
            options=[],
            rows=4,
            layout=Layout(width='100%', display='none'),
            style={'description_width': '60px'},
        )

        self.residues_fft_controls = VBox(
            [
                HBox([
                    self.residues_fft_range,
                    self.residues_fft_lb,
                    self.residues_fft_plot_button,
                ]),
                HBox([
                    self.residues_fft_amplitude,
                    self.residues_fft_runs,
                ]),
                self.residues_fft_groups,
                self.residues_fft_notice,
                self.residues_fft_status,
                self.residues_fft_output,
            ],
            layout=Layout(width='100%'),
        )

        self._residues_fft_cache = None
        self._residues_fft_updating = False

        # Commit a typed range with Enter or when leaving the field.
        self.residues_fft_range.continuous_update = False

        self.residues_fft_range.observe(
            self._on_residues_fft_view_change,
            names='value',
        )
        self.residues_fft_amplitude.observe(
            self._on_residues_fft_view_change,
            names='value',
        )

        self.residues_fft_groups.observe(
            self._on_residues_fft_view_change,
            names='value',
        )

        self.residues_fft_runs.observe(
            self._on_residues_fft_inputs_change,
            names='value',
        )
        self.residues_fft_lb.observe(
            self._on_residues_fft_inputs_change,
            names='value',
        )
# Shared lower area: its children change with the selected action.
        self.plots_content = VBox(
            [self.csv_notice],
            layout=Layout(width='100%'),
        )

        self.plots_box = VBox(
            [
                HBox([
                    self.csv_select_button,
                    self.data_plot_mode,
                    self.residues_fft_button,
                ]),
                self.plots_content,
            ],
            layout=Layout(width='900px'),
        )

        self.csv_select_button.on_click(self._on_csv_open)
        self._refresh_csv_selection()

        logo_file = resources.files('mujpy.logo').joinpath("logo.png")
        logo_image = logo_file.read_bytes()
        logo = Box([Image(value=logo_image)],layout=Layout(width='114px',height='100px'))
        # mujpy_version = version.split('+') 
        # mujpy_version[1] = mujpy_version[1][:6]
        about_text = "mujpy        "+'version '+version.split('+')[0] # mujpy_version[0]

        about_text += "\npython μSR data analysis"
        about_text += "\nby R. De Renzi 2017-2026"
        about_text += "\n_________________________________________________"
        about_text += "\ncontributors, direct and indirect"
        about_text += "\nmusr2py: P. Bonfà (wrapper), A. Amato, A. Raselli"
        about_text += "\ndynamical KT: G. Allodi"
        about_text += "\nideas stolen from: A. Suter (musrfit)"
        about_text += "\ncgi-bin fetch and ideas: Z. Salman"
        about_text += "\nroot by uproot (muroot2py wrapper)"
        about_text += "\nnexus by nexusformat /muisis2py wrapper)"
        about_text += "\n_________________________________________________"
        about_text += '\n\nMinuit parameters for available components (two unique letters)\n(x is a time array [μs])'
        for c in _available_components_():
            about_text += '\n{}: {}'.format(c['name'],c['tip'].replace('\n    ',' ',2))
        about = HBox([logo,Textarea(
            value = about_text,
            disabled=True, # Prevents users from editing the text
            layout=Layout(width='786px',height='360px')           #,height='250px' # Height constraint triggers the scrollbar
            )],layout=Layout(width='900px'))
        dialog = VBox([LG_modal,DL_modal,self.LF_modal,HBox([])],layout=Layout(width='786px',height='100%'))

        self.tab = Tab(
            [
                dash,
                self.fetch_box,
                self.logtab_box,
                dialog,
                self.plots_box,
                about,
            ],
            layout=Layout(width='940px'),
        )
        self.tab.titles = [
            'Fit', 'Fetch data', 'Log', 'Dialogs',
            'Plots', 'About',
        ]
        self.tab.add_class(custom_css)
        self.tab.selected_index = 0
        with self._gui_output:
            display(self.tab)
        # Button( icon = 'fa-trash' #, <i class="fa-thin fa-trash"></i>
        #https://stackoverflow.com/questions/60116974/what-is-the-icon-argument-for-ipywidgets-button

        # the following block should grant that the text ouptut is scrolled to the bottom
        from IPython.display import Javascript
        
        display(Javascript(r"""
        (() => {
            const selector = ".SCROLL_CLASS";
        
            function install() {
                const box = document.querySelector(selector);
                if (!box) return false;
                if (box._mujpyScrollObserver) return true;
        
                const scroll = () => requestAnimationFrame(() => {
                    box.scrollTop = box.scrollHeight;
                });
        
                const observer = new MutationObserver(scroll);
                observer.observe(box, {
                    childList: true,
                    subtree: true,
                    characterData: true
                });
                box._mujpyScrollObserver = observer;
        
                // Also scroll when the hidden Log tab becomes visible.
                const resizeObserver = new ResizeObserver(scroll);
                resizeObserver.observe(box);
                box._mujpyResizeObserver = resizeObserver;
        
                scroll();
                return true;
            }
        
            if (!install()) {
                const waiting = new MutationObserver(() => {
                    if (install()) waiting.disconnect();
                });
        
                waiting.observe(document.body, {
                    childList: true,
                    subtree: true,
                    attributes: true,
                    attributeFilter: ["class"]
                });
            }
        })();
        """.replace("SCROLL_CLASS", self._log_scroll_class)))
