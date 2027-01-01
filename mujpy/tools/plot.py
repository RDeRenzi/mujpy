def plot_parameters(nsub,labels,fig=None): 
    r"""
    standard plot of fit parameters vs B,T (or X to be implemente)
    
    input::

       nsub,        number of subplots <6
       labels,      dict of labels, 
                        e.g. {title:title, 
                            xlabel:'T [K]', 
                            ylabels: ['asym','$\lambda$','$\sigma$,...]}
       fig          standard fig e.g self.fig_pars
       
    output::

       ax           array of axes
                        one dim (top to bottom) 
                        again, for two columns

    Assumes global parameters are plotted and plt index is ax index     
    """
    import matplotlib.pyplot as P
    nsubplots = nsub if nsub!=5 else 6 # nsub = 5 is plotted as 2x3 
    # select layout, 1 , 2 (1,2) , 3 (1,3) , 4 (2,2) or 6 (3,2)
    nrc = {
            '1':(1,[]),
            '2':(2,1),
            '3':(3,1),
            '4':(2,2),
            '5':(3,2),
            '6':(3,2)
            }
    figsize = {
                '1':(5,4),
                '2':(5,6),
                '3':(5,8),
                '4':(8,6),
                '5':(8,8),
                '6':(8,8)
                } 
    spaces = {
                '1':[],
                '2':{'hspace':0.05,'top':0.90,'bottom':0.09,'left':0.13,'right':0.97,'wspace':0.03},
                '3':{'hspace':0.05,'top':0.90,'bottom':0.09,'left':0.08,'right':0.97,'wspace':0.03},
                '4':{'hspace':0.,'top':0.90,'bottom':0.09,'left':0.08,'right':0.89,'wspace':0.02},
                '5':{'hspace':0.,'top':0.90,'bottom':0.09,'left':0.08,'right':0.89,'wspace':0.02},
                '6':{'hspace':0.,'top':0.90,'bottom':0.09,'left':0.08,'right':0.89,'wspace':0.02}
                }
    if fig: # has been set to a handle once
       fig.clf()
       P.ioff()
       if nrc[str(nsub)][1]: # not a single subplot
           fig,ax = P.subplots(nrc[str(nsub)][0],nrc[str(nsub)][1],
                               figsize=figsize[str(nsub)],sharex = 'col', 
                               num=fig.number) # existed, keep the same number
           fig.subplots_adjust(**spaces[str(nsub)]) # fine tune in dictionaries
       else: # single subplot
           fig,ax = P.subplots(nrc[str(nsub)][0],
                                figsize=figsize['1'],
                                num=fig.number) # existed, keep the same number
    else: # handle does not exist, make one
       if nrc[str(nsub)][1]: # not a single subplot
           fig,ax = P.subplots(nrc[str(nsub)][0],nrc[str(nsub)][1],
                               figsize=figsize[str(nsub)],sharex = 'col') # first creation
           fig.subplots_adjust(**spaces[str(nsub)]) # fine tune in dictionaries
       else: # single subplot
           fig,ax = P.subplots(nrc[str(nsub)][0],
                                figsize=figsize['1']) # first creation

    P.ion()
    fig.canvas.manager.set_window_title('Fit parameters') # the title on the window bar
    fig.suptitle(labels['title']) # the sample title
    axout=[]
    axright = []
    if nsubplots>3: # two columns (nsubplots=6 for nsub=5)
        ax[-1,0].set_xlabel(labels['xlabel']) # set right xlabel
        ax[-1,1].set_xlabel(labels['xlabel']) # set left xlabel
        nrows = int(nsubplots/2) # (nsubplots=6 for nsub=5), 1, 2, 3
#        for k in range(0,nrows-1): 
#            ax[k,0].set_xticklabels([]) # no labels on all left xaxes but the last
#            ax[k,1].set_xticklabels([]) # no labels on all right xaxes but the last
        for k in range(nrows):
            axright.append(ax[k,1].twinx()) # creates replica with labels on right
            axright[k].set_ylabel(labels['ylabels'][nrows+k]) # right ylabels
            ax[k,0].set_ylabel(labels['ylabels'][k]) # left ylabels
            axright[k].tick_params(left=True,direction='in') # ticks in for right subplots
            ax[k,0].tick_params(top=True,right=True,direction='in') # ticks in for x axis, right subplots
            ax[k,1].tick_params(top=True,left=False,right=False,direction='in') # ticks in for x axis, right subplots
            ax[k,1].set_yticklabels([])
            axout.append(ax[k,0])    # first column
        for k in range(nrows):
            axout.append(axright[k])    # second column axout is a one dimensional list of axis   
    else: # one column
        ax[-1].set_xlabel(labels['xlabel']) # set xlabel
        for k in range(nsub-12): 
            ax[k].set_xticklabels([]) # no labels on all xaxes but the last
        for k in range(nsub):
            ylab = labels['ylabels'][k]
            if isinstance(ylab,str): # ylab = 1 for empty subplots
                ax[k].set_ylabel(ylab) # ylabels
                ax[k].tick_params(top=True,right=True,direction='in') # ticks in for right subplots
        axout = ax    # just one column
    return fig, axout

###
# fitplot
###    

def plotile(x,xdim=0,offset=0):
    """
    Produces a tiled plot, e.g asymmetries displaced vertically by 

    input::

        x,      2D array

    ``*kwargs`` = default::

        xdim = 0,       means xdim = x.shape[0], else xdim
        offset = 0,     y-axis, 2D array

    example::

        x.shape = (1,1000) # a 1d frequency vector
        y.shape = (4,1000) # four spectra in a 2d column 
        xt = plotile(x,4) # a 2d column of 4 identical copies of x  
        yt = plotile(y,offset=0.1) #  a copy of y with shifted vertically for clarity
        plot(xt.transpose(),yt.transpose()) # a vertically shifted multiplot

    """

    # x is an array(x.shape[0],x.shape[1])
    # xoffset is a step offset
    # xdim = x.shape[0] if xdim == 0 else xdim
    # each row is shifted by xoffset*n, where n is the index of the row  
    # 
    # 
    from copy import deepcopy
    from numpy import tile, arange
    xt = deepcopy(x)
    if xdim != 0: # x is a 1D array, must be tiled to xdim
        xt = tile(xt,(int(xdim),1)) # this numpy tile produces a column of xt replicas
    if offset != 0:
        xt += tile(offset*arange(xt.shape[0]),(x.shape[1],1)).transpose()
    return xt

#####################
# mufitplot figures #
#####################

def set_fig(num,nrow,ncol,title,**kwargs): 
    """
    [re]creates fig, ax

    input::

        num,            figure number (static, to keep the same window) 
        nrow,           number of subplots rows
        ncol,           and columns 
        ``**kwargs``    a dict of keys to pass to subplots as is

    initializes fig when first called 
    or after accidental killing
    """

    import matplotlib.pyplot as P
    if P.fignum_exists(num):  # True or False 
        fig = P.figure(num, clear=True) 
        for ax in fig.axes:
            ax.clear
    else:
        fig,ax = P.subplots(nrow, ncol, num = num, **kwargs)
        fig.canvas.manager.set_window_title(title)
    return fig, ax  

def set_single_fit(out,fig,model,early_late,data,group,run_title,chi_dof,data_late,chi_dof_late,rrf=0,rf_factor=1):#,canvas=None):
    """
    call single mufitplot, static

    input::

        out,            Output for plot, None for Qt backend
        fig,            handle
        model,          name
        early_late      bool,
        data            [t,y,ey,f_res,tf,f,dy_fit] 
        group           [fgroup,bgroup,,alpha]
        run_title       for figure title
        chi_dof,        [nu,chi], n of dof, chi2
        data_late,      like data if early_late False
        chi_dof_late    [nu_e,nu_l,chi_e,chi_l,w_e,w_l]
        rrf=0           ditto
    
    output: 
    
        fig,            to reuse fig window
    
    """

    import matplotlib.pyplot as P
    from numpy import hstack   
    from matplotlib.font_manager import get_font_names as font_names
    from mujpy.tools.plot import errorb, plot_fit, decorate_data, decorate_data_late
    from mujpy.tools.plot import plot_res, decorate_res, decorate_res_late, plot_txt, plot_chi2
        
    font = {'size':10}
    P.rc('font', **font)
    prop_cycle = P.rcParams['axes.prop_cycle']
    color = prop_cycle.by_key()['color']
    # data and residues, data_early and residue early: color[0] 
    # fit, both early and late: color[1]
    # data_late and residue_late: color [2]

    t, y, ey, f_res, tf, f, dy_fit = data
    fgroup, bgroup, alpha = group
    nu_fit, chi_fit = chi_dof  
      
    if early_late:
        ncols, width_ratios = 3,[2,2,1]
    else:
        ncols, width_ratios = 2,[4,1]

    if fig:
        fig, ax  = P.subplots(2,ncols,sharex = 'col', 
                     gridspec_kw = {'height_ratios':[3,1],'width_ratios':width_ratios},
                                    clear=True,
                                    num=fig.number)
        fig.subplots_adjust(hspace=0.05,top=0.90,bottom=0.12,right=0.97,wspace=0.03)
    else: # handle does not exist, make one
        fig, ax  = P.subplots(2,ncols,figsize=(6,4),sharex = 'col',
                     gridspec_kw = {'height_ratios':[3, 1],'width_ratios':width_ratios})
        fig.canvas.manager.set_window_title('Fit')
        fig.subplots_adjust(hspace=0.05,top=0.90,bottom=0.12,right=0.97,wspace=0.03)

    
    if early_late: 
        t_late, y_late, ey_late, f_late_res, tfl, fl, dy_fit_early, dy_fit_late = data_late
        nu_fit_early,nu_fit_late, chi_fit_early,chi_fit_late,w_early,w_late = chi_dof_late
        [[ax_early,ax_late,ax_txt],[ax_early_res,ax_late_res,ax_chi]] = ax
        ytot, rtot = hstack((y,y_late)), hstack((y-f_res,y_late-f_late_res))
        ym,yM,rm,rM = ytot.min()-0.05,ytot.max()+0.01,rtot.min()-0.005,rtot.max()+0.005
        _,_,_ = errorb(ax_early,t,y,ey,color[0])
        _ = plot_fit(ax_early,tf,f,color[1])
        _ = plot_res(ax_early_res,t,y-f_res,color[0])
        _,_,_ = errorb(ax_late,t_late,y_late,ey_late,color[2])
        _ = plot_fit(ax_late,tfl,fl,color[1])
        _ = plot_res(ax_late_res,t_late,y_late-f_late_res,color[2])
        decorate_data(ax_early,t,ym,yM)
        _,_,_,_ = decorate_res(ax_early_res,t,ey,rm,rM)
        decorate_data_late(ax_late,t_late,ym,yM)
        _,_,_,_ = decorate_res_late(ax_late_res,t_late,ey_late,rm,rM)
    else:
        [[ax_fit,ax_txt],[ax_res,ax_chi]] = ax 
        ym,yM,rm,rM = y.min()-0.05,y.max()+0.01,(y-f_res).min()-0.005,(y-f_res).max()+0.005
        nu_fit_early,nu_fit_late,dy_fit_early,w_early = None, None, None, None
        dy_fit_late,w_late,chi_fit_early,chi_fit_late = None, None, None, None
        _,_,_ = errorb(ax_fit,t,y,ey,color[0])
        _ = plot_fit(ax_fit,tf,f,color[1])
        _ = plot_res(ax_res,t,y-f_res,color[2])
        decorate_data(ax_fit,t,ym,yM)
        _,_,_,_ = decorate_res(ax_res,t,ey,rm,rM)
        
    # leftmost text (top) and error distribution plot (bottom) - chi are scalar in single
    #(ax,nu_fit,nu_early,nu_late,chi_fit,chi_early,chi_late,fgroup,bgroup,alpha,ylim)
    _,_,_,_,_,_,_,_,_ = plot_txt(ax_txt,model,
                                 nu_fit,
                                 nu_fit_early,
                                 nu_fit_late,
                                 chi_fit,
                                 chi_fit_early,
                                 chi_fit_late,
                    fgroup[0],bgroup[0],alpha[0],[-5,ym])

    #nu_fit = nu_fit * rf_factor

    # (ax,dy_fit,nu_fit,dy_early,w_early,dy_late,w_late)
    _,_,_,_,_,_,_,_ = plot_chi2(ax_chi,
                                      dy_fit,
                                      nu_fit,
                                      dy_fit_early,
                                      w_early,
                                      dy_fit_late,
                                      w_late)   

    if rrf:
        string = r'$\nu_R=$'+'{:.1f}MHz   '.format(rrf)
        P.suptitle(string+run_title[0],x=-0.125,ha='right')
    else:
        P.suptitle(run_title[0])                           

    if out is not None:  # ipympl; Qt receives out=None
        from IPython.display import display
        with out:
            display(fig.canvas)

    return fig

def set_sequence_fit(out,fig,model,early_late,data,group,run_title,chi_dof,data_late,chi_dof_late,rrf=0, rf_factor= 1):
    """
    call sequence mufitplot, with animation

    input::

        see set_single_fit, same input, arrays are multidimensional
    
    output: 

        fig,        to reuse fig window

    """

    import matplotlib.pyplot as P
    from matplotlib.pyplot import rcParams

    from numpy import hstack, vstack   
    from matplotlib.font_manager import get_font_names as font_names
    from mujpy.tools.plot import errorb, plot_fit, decorate_data, decorate_data_late
    from mujpy.tools.plot import plot_res, decorate_res, decorate_res_late, plot_txt, plot_chi2
    from mujpy.tools.plot import display_anim
    #from functools import partial
    from datetime import datetime

    def animate_fit(i): 
        """
        anim function
        
        update::
            
            errorbar data, fit, residues and their color,
            chisquares, their histograms 

        """

        from  numpy import histogram, array
        # early_late == False if data_late == None
        #early_late = False if data_late == None else False

        #global ax_0
        if rrf:
            supti.set_text(stringrrf+run_title[i]) 
        else:
            supti.set_text(run_title[i]) 
        line.set_ydata(y[i]) # begin errorbar
        segs = [array([[q,w-a],[q,w+a]]) for q,w,a in zip(t,y[i],ey[i])]
        ye[0].set_segments(segs) 

        # update fit plot 
        fline.set_ydata(f[i]) # fit

        # update residues
        res.set_ydata(y[i]-f_res[i]) # residues
        linesp.set_ydata(ey[i])        
        linesm.set_ydata(-ey[i])        
        line2sp.set_ydata(2*ey[i])        
        line2sm.set_ydata(-2*ey[i])        

        # update chi2 histogram, entire fit   
        nhistf,_ = histogram(dy_fit[i],xbin)
        top = bottom + nhistf
        vertf[1::5, 1] = top
        vertf[2::5, 1] = top

        # update text
        if len(fgroup)==1:
            string1 = 'F-B: {} - {}\n'.format(fgroup[0],bgroup[0])
            string1 += r'$\alpha=$ {:.4f}'.format(alpha[0])
        else:
            ig = i%len(fgroup)
            string1 = 'F-B: {} - {}\n'.format(fgroup[ig],bgroup[ig])
            string1 += r'$\alpha=$ {:.4f}'.format(alpha[ig])
        string1 += '\n'
        string1 += r'$\chi^2_f=$ {:.3f}'.format(chi_fit[i])
        string1 += '\n ({:.3f}-{:.3f})\n{:.1f} dof'.format(lc,hc,nu_fit) 
        text1.set_text(string1)

        if early_late:
        # update late replica
            # begin errorbar
            linel.set_ydata(y_late[i]) 
            segs = [array([[q,w-a],[q,w+a]]) for q,w,a in zip(t_late,y_late[i],ey_late[i])]
            yel[0].set_segments(segs) 

            # fit
            flinel.set_ydata(fl[i]) 
            
            # residues
            resl.set_ydata(y_late[i]-f_late_res[i]) 
            # std, 2std lines
            linespl.set_ydata(ey_late[i])        
            linesml.set_ydata(-ey_late[i])        
            line2spl.set_ydata(2*ey_late[i])        
            line2sml.set_ydata(-2*ey_late[i])        

            # chi2 histograms
            nhiste,_ = histogram(dy_fit_early[i],xbin,weights=w_early)
            top = bottom + nhiste
            verte[1::5, 1] = top
            verte[2::5, 1] = top
            nhistl,_ = histogram(dy_fit_late[i],xbin,weights=w_late)
            top = bottom + nhistl
            vertl[1::5, 1] = top
            vertl[2::5, 1] = top
            
            #nufitplot.set_ydata(nufit[i]*yh)
            string2 = r'$\chi^2_e=$ {:.3f}'.format(chi_fit_early[i])
            string2 += '\n({:.3f}-{:.3f})'.format(lce,hce)
            string3 = r'$\chi^2_l=$ {:.3f}'.format(chi_fit_late[i])
            string3 += '\n({:.3f}-{:.3f})'.format(lcl,hcl)
            text2.set_text(string2)
            text3.set_text(string3)

            return (line, ye, fline, res, linel, yel, flinel, resl, linesp, linesm, line2sp,       
                line2sm, linespl, linesml, line2spl, line2sml, vertf, vertl, verte, text1,text2, text3)
        return line, ye, fline, res, linesp, linesm, line2sp, line2sm, vertf, text1
              
    def init_animate_fit():
        """
        anim init fit function, blitting (see wikipedia) to give a clean slate 
        """

        from  numpy import histogram, array
         #global ax_0

        if rrf:
            supti.set_text(stringrrf+run_title[0]) 
        else:
            supti.set_text(run_title[0]) 
        line.set_ydata(y[0]) # begin errorbar
        segs = [array([[q,w-a],[q,w+a]]) for q,w,a in zip(t,y[0],ey[0])]
        ye[0].set_segments(segs)
        fline.set_ydata(f[0]) # fit
        res.set_ydata(y[0]-f_res[0]) # residues
        linesp.set_ydata(ey[0])        
        linesm.set_ydata(-ey[0])        
        line2sp.set_ydata(2*ey[0])        
        line2sm.set_ydata(-2*ey[0])        

        # update chi2 histogram, entire fit   
        nhistf,_ = histogram(dy_fit[0],xbin)
        top = bottom + nhistf
        vertf[1::5, 1] = top
        vertf[2::5, 1] = top

        # update text
        string1 = 'F-B: {} - {}\n'.format(fgroup[0],bgroup[0])
        string1 += r'$\alpha=$ {:.3f}'.format(alpha[0])
        string1 += '\n'
        string1 += r'$\chi^2_f=$ {:.3f}'.format(chi_fit[0])
        string1 += '\n ({:.3f}-{:.3f})\n{:.1f} dof'.format(lc,hc,nu_fit) 
        text1.set_text(string1)

        if early_late:
        # update late replica
            # begin errorbar
            linel.set_ydata(y_late[0]) 
            segs = [array([[q,w-a],[q,w+a]]) for q,w,a in zip(t_late,y_late[0],ey_late[0])]
            yel[0].set_segments(segs) 

            # fit
            flinel.set_ydata(fl[0]) 
            
            # residues
            resl.set_ydata(y_late[0]-f_late_res[0]) 
            # std, 2std lines

            # std, 2std lines
            linespl.set_ydata(ey_late[0])        
            linesml.set_ydata(-ey_late[0])        
            line2spl.set_ydata(2*ey_late[0])        
            line2sml.set_ydata(-2*ey_late[0])        
            # chi2 histograms
            nhiste,_ = histogram(dy_fit_early[0],xbin,weights=w_early)
            top = bottom + nhiste
            verte[1::5, 1] = top
            verte[2::5, 1] = top
            nhistl,_ = histogram(dy_fit_late[0],xbin,weights=w_late)
            top = bottom + nhistl
            vertl[1::5, 1] = top
            vertl[2::5, 1] = top
            
            #nufitplot.set_ydata(nufit[i]*yh)
            string2 = r'$\chi^2_e=$ {:.4f}'.format(chi_fit_early[0])
            string2 += '\n({:.2f}-{:.2f})'.format(lce,hce)
            string3 = r'$\chi^2_l=$ {:.4f}'.format(chi_fit_late[0])
            string3 += '\n({:.2f}-{:.2f})'.format(lcl,hcl)
            text2.set_text(string2)
            text3.set_text(string3)
            return (line, ye, fline, res, linel, yel, flinel, resl, linesp, linesm, line2sp,
            line2sm, linespl, linesml, line2spl, line2sml, vertf, vertl, verte, text1,text2, text3)
        return line, ye, fline, res, linesp, linesm, line2sp, line2sm, vertf, text1



## set_sequence_fit begins here
    font = {'size':10}
    P.rc('font', **font)
    prop_cycle = P.rcParams['axes.prop_cycle']
    color = prop_cycle.by_key()['color']
    anim_delay = 1000.
#        # unpack data, chi_dof
#        # data packed by mufitplot: 
#        # chi_dof packed by mufitplot: 

    t, y, ey, f_res, tf, f, dy_fit = data

    fgroup, bgroup, alpha = group
    nu_fit, chi_fit = chi_dof
    for k in range(len(chi_fit)):
        n = len(chi_fit)
      
    if early_late:
        ncols, width_ratios = 3,[2,2,1]
    else:
        ncols, width_ratios = 2,[4,1]

    try:    
        fig.clf()
        fig, ax  = P.subplots(2,ncols,sharex = 'col', 
                     gridspec_kw = {'height_ratios':[3,1],'width_ratios':width_ratios},
                                    num=fig.number)
        fig.subplots_adjust(hspace=0.05,top=0.90,bottom=0.12,right=0.97,wspace=0.03)
    except: # handle does not exist, make one
        fig, ax  = P.subplots(2,ncols,figsize=(6,4),sharex = 'col',
                     gridspec_kw = {'height_ratios':[3, 1],'width_ratios':width_ratios})
        fig.canvas.manager.set_window_title('Fit')
        fig.subplots_adjust(hspace=0.05,top=0.90,bottom=0.12,right=0.97,wspace=0.03)

    if early_late:   
        t_late, y_late, ey_late, f_late_res, tfl, fl, dy_fit_early, dy_fit_late = data_late
        nu_fit_early,nu_fit_late, chi_fit_early,chi_fit_late,w_early,w_late = chi_dof_late
        [[ax_early,ax_late,ax_txt],[ax_early_res,ax_late_res,ax_chi]] = ax

        now = datetime.now()
        dt_string = now.strftime("%d/%m/%Y %H:%M:%S")
        for k in range(n):  # ytot rtot for gettimg absolute max min of data and residue plots
            yt, rt = hstack((y[k],y_late[k])), hstack((y[k]-f_res[k],y_late[k]-f_late_res[k]))
            if k==0:
                ytot, rtot = yt, rt
            else:
                ytot, rtot = vstack((ytot,yt)), vstack((rtot,rt))            
        ym,yM,rm,rM = ytot.min()-0.05,ytot.max()+0.01,rtot.min()-0.005,rtot.max()+0.005
        xtgl,ytgl = 1.35*t.min()-0.35*t.max(), 1.45*rm-0.65*rM
        ax_early_res.text(xtgl,ytgl,'Click to pause/resume',fontsize='small')
        ax_early.text(xtgl,yM+0.01,dt_string,fontsize='small')
 
 
        line, xe, ye = errorb(ax_early,t,y[0],ey[0],color[0])
        fline = plot_fit(ax_early,tf,f[0],color[1])
        res = plot_res(ax_early_res,t,y[0]-f_res[0],color[0])
        linel, xel, yel = errorb(ax_late,t_late,y_late[0],ey_late[0],color[2])
        flinel = plot_fit(ax_late,tfl,fl[0],color[1])
        resl = plot_res(ax_late_res,t_late,y_late[0]-f_late_res[0],color[2])
        decorate_data(ax_early,t,ym,yM)
        linesp,linesm,line2sp,line2sm = decorate_res(ax_early_res,t,ey[0],rm,rM)
        decorate_data_late(ax_late,t_late,ym,yM)
        linespl,linesml,line2spl,line2sml = decorate_res_late(ax_late_res,t_late,ey_late[0],rm,rM)
        
        # if multigroup_in_components (here unknown) nufit=0.5*nufit, find a hack
        # nufit 

        vertf, nhistf, bottom, xbin, vertl, nhistl, verte, nhiste = plot_chi2(
                                                            ax_chi,dy_fit[0],nu_fit,
                                                            dy_fit_early[0],w_early,
                                                            dy_fit_late[0],w_late)
            #(ax,nu_fit,nu_early,nu_late,chi_fit,chi_early,chi_late,fgroup,bgroup,alpha,ylim)

        text1, lc, hc, text2, lce, hce, text3, lcl, hcl  = plot_txt(
                                                                    ax_txt,model,
                                                                    nu_fit,
                                                                    nu_fit_early,
                                                                    nu_fit_late,
                                                                    chi_fit[0],
                                                                    chi_fit_early[0],
                                                                    chi_fit_late[0],
                                                                    fgroup[0],
                                                                    bgroup[0],
                                                                    alpha[0],
                                                                    [-5,ym])
#        chi_dof = chi_dof + [lc,hc]
#        chi_dof_lhc = chi_dof_late + [lce,hce,lcl,hcl]
# 
#        anim_handles = [line,xe,ye,fline,res,
#                        linel,xel,yel,flinel,resl,
#                        linesp,linesm,line2sp,line2sm,
#                        linespl,linesml,line2spl,line2sml,
#                        vertp, codep, bottom, xbin, 
#                        vertl, codel, 
#                        verte, codee,
#                        text1, text2, text3]
    else:
        [[ax_fit,ax_txt],[ax_res,ax_chi]] = ax 
        ym,yM,rm,rM = y.min()-0.05,y.max()+0.01,(y-f_res).min()-0.005,(y-f_res).max()+0.005
        xtgl,ytgl = 1.125*t.min()-0.125*t.max(), 1.5*rm-0.5*rM
        ax_res.text(xtgl,ytgl,'Click to toggle pause/resume',fontsize='medium')
        ax_fit.text(xtgl,yM,' ',fontsize='small') # ' ' ex dt_string, may be used for another info!
        nu_fit_early,nu_fit_late,dy_early = n*[None], n*[None], n*[None],
        w_early,dy_late,w_late = n*[None], n*[None], n*[None]


        line, xe, ye = errorb(ax_fit,t,y[0],ey[0],color[0])
        fline = plot_fit(ax_fit,tf,f[0],color[1])
        res = plot_res(ax_res,t,y[0]-f_res[0],color[0])
        decorate_data(ax_fit,t,ym,yM)
        linesp,linesm,line2sp,line2sm = decorate_res(ax_res,t,ey[0],rm,rM)
        #vertp, codep, bottom, xbin, patchfit, vertl, codel, verte, codee, patchlate, patchearly
        vertf, nistf, bottom,xbin,_,_,_,_ = plot_chi2(ax_chi,
                                                 dy_fit[0],nu_fit,
                                                 None,None,
                                                 None,None)
        #nu_fit = nu_fit * rf_factor

        # (ax,nu_fit,nu_early,nu_late,chi_fit,chi_early,chi_late,fgroup,bgroup,alpha,ylim)
        text1, lc, hc,_,_,_,_,_,_ = plot_txt(ax_txt,model,nu_fit,None,None,
                                    chi_fit[0],None,None,
                                    fgroup[0],bgroup[0],alpha[0],[-5,ym])

    ax_0 = ax_early if early_late else ax_fit
    title = run_title
    supti = P.suptitle(run_title[0]) # 'large','small'
    anim = display_anim(animate_fit,run_title,init_animate_fit, anim_delay, out, fig)
    if rrf:
        stringrrf = r'$\nu_R=$'+'{:.1f}MHz   '.format(rrf)
        supti = P.suptitle(stringrrf+run_title[0])#,x=-0.125,ha='right')    

    fig._my_anim = anim
    
    return fig

def set_figure_fft(out,fig,model_name,ylabel,f,ap,apf,ep,group,run_title):
    """
    draw the mufitplot FFT figure, anim for 2,3d a, af

    input::

        fig_fft figure handle
        model_name e.g. "mgml"
        f frequency slice
        a data fft real part slice
        af partial model fft real part slice
        e, scalar, std on a, af
    """

    from numpy import arange, array
    from mujpy.tools.tools import autops, ps, _ps_acme_score, _ps_peak_minima_score
    from copy import deepcopy
    import matplotlib.pyplot as P
    from matplotlib.path import Path
    import matplotlib.patches as patches
    import matplotlib.animation as animation
    from matplotlib.font_manager import get_font_names as font_names
    #family = 'Ubuntu' if 'Ubuntu' in font_names() else 'Arial'
    ###################
    # PYPLOT ANIMATIONS
    ###################
    def animate_fft(i):
        """
        anim function
        
        updates::
            
            fft data, fit fft and their color 

        """
        # color = next(ax_fft._get_lines.prop_cycler)['color']
        ax_fft.set_title(run_title[i])
        marks.set_ydata(ap[i,:])
        segs = [array([[q,w-a],[q,w+a]]) for q,w,a in zip(f,ap[i],ap[0]-ap[0]+ep[0])]
        ye[0].set_segments(segs)
        fline.set_ydata(apf[i,:])
        return marks, ye, fline


    def init_animate_fft():
        """
        anim init function blitting (see wikipedia) to give a clean slate 
        """
        ax_fft.set_title(run_title[0])
        marks.set_ydata(ap[0,:])
        segs = [array([[q,w-a],[q,w+a]]) for q,w,a in zip(f,ap[0],ap[0]-ap[0]+ep[0])]
        ye[0].set_segments(segs)
        fline.set_ydata(apf[0,:])
        return marks, ye, fline 

    paused_fft = False

    def toggle_pause_fft(*args, **kwargs):
        if aused_fft:
            anim_fft.event_source.start() # matplotlib.__version__ >= 3.4 
            # animation.event_source.start()
        else:
            anim_fft.event_source.stop() # if matplotlib.__version__ >= 3.4 
            # animation.event_source.stop()
        paused_fft = not paused_fft   
    
    ########################
    # build or recall Figure
    ########################
    font = {'size':10} # 'family':family,
    P.rc('font', **font)
    anim_delay = 1000.

    if fig_fft: # has been set to a handle once
        fig_fft.clf()
        fig_fft,ax_fft = P.subplots(num=fig_fft.number)
    else: # handle does not exist, make one
        fig_fft,ax_fft = P.subplots(figsize=(6,4))
        fig_fft.canvas.manager.set_window_title('FFT')
    ax_fft.set_xlabel('Frequency [MHz]')
    ax_fft.set_title(run_title[0]+' - '+model_name)
    xm, xM = f.min(),f.max()                    
    ax_fft.set_xlim(xm,xM)


    yM = 1.02*max(ap.max(),apf.max())
    ym = min(0,1.02*ap.min(),1.02*apf.min())
    if len(ap.shape)==1: # single 
        ax_fft.errorbar(f,ap,'o',yerr=ep,ms=2,alpha=0.8)
        ax_fft.plot(f,apf,'-',lw=1,alpha=0.8)
    ##########################
    # animation initial plot #
    ##########################
    else: # multigroup and/or multirun

        marks, xe, ye, = ax_fft.errorbar(f,ap[0,:],fmt='o',yerr=ep[0],ms=2,alpha=0.8)
        fline, = ax_fft.plot(f,apf[0,:],'-',lw=1,alpha=0.8)
        #######
        # anim
        #######
    ax_fft.set_ylim(ym,yM)
    
    ax_fft.text(0.75*xM,ym-0.125*(yM-ym),'Click to pause/resume',fontsize='medium')
#    ydat = 1.01*yM
#    ax_early.text(,ydat,dt_string,fontsize='small')
    if len(ap.shape)>1:
        anim_fft = animation.FuncAnimation(self.fig_fft, animate_fft, 
                                                frames=range(len(run_title)),
                                                init_func=init_animate_fft,
                                                interval=anim_delay,
                                                repeat=True,
                                                blit=False)
        fig_fft.canvas.mpl_connect('button_press_event', toggle_pause_fft)


    ax_fft.set_ylabel(ylabel)

    fig_fft.canvas.manager.window.tkraise()

##########################
# Actual pyplot commands
##########################

def errorb(ax,t,y,ey,color):
    """
    returns handles of ax.errorbar(t,y,yerr=ey,mfc=color,...)

    input::

        ax,         axis handle, 
        t,          time  
        y,          data
        ey,         error
        
    ``**kwargs``::
        
        accepts standard errorbar ones      
    
    output::
        
        line, xe, ye,   three handles for the animations
    
    Works for early, late, whole, depending on input

    To ignore handles for single run: dum, = errorb(...)
    
    Draws errorbar of data
    """

    # print('tools.plot errorb t.shape, y.shape {}, {}'.format(t.shape, y.shape))
    line, xe, ye, = ax.errorbar(t,y,yerr=ey,fmt='o',elinewidth=1.0,
                                    ecolor=color,mec=color,mfc=color,
                                    ms=2.0,zorder=0, alpha=0.5) # errorbar of data
    return line, xe, ye

def plot_fit(ax,t,f,color):
    """
    returns captured handles calling ax.plot(t,f,yerr=ey,mfc=color,...)

    input::
        ax,         axis handle
        t, f,       time fit
        color,      line color

    output::

        fline,      fit line handle for animation
    
    Ignore handle for single run: dum = plot_fit(...)

    Draws overlayed fit     
    """

    from matplotlib.pyplot import rcParams
    fline, = ax.plot(t,f,'-',lw=1.5,alpha=1,zorder=2,color=color) # fit
    return fline
     
def decorate_data(ax,t,ym,yM):
    """
    sets x limits (forces 0), y limits, writes y_label 'Asymmetry'

    input:.

        ax,     axis handle
        t,      x array 0, x.max()
        ym, yM  y limits
    """

    ax.set_xlim(0,t.max())
    ax.set_ylim(ym,yM)
    ax.set_ylabel('Asymmetry')

def decorate_data_late(ax,t,ym,yM):
    """
    sets x strong limits, y limits, writes x_label, removes y ticks

    input::

        ax,     axis handle
        t,      x array x[0] x.max()
        ym, yM  y limits
    """

    from matplotlib import ticker
    ax.set_xlim(t[0],t.max())
    ax.set_ylim(ym,yM)
    ax.yaxis.set_major_formatter(ticker.NullFormatter())# 

def plot_res(ax,t,dy,color): 
    """
    Draws residues, returns handle         

    input::

        ax,         axis handle
        t, dy,      time, residues
        color,      index = 0, 2 
                        for early (whole) or late

    output::

        res     residue line handle for animation
    
    Ignore handle for single run: dum = plot_res(...)
    """

    res, = ax. plot(t,dy,'-',lw=1.0,alpha=0.8,zorder=2,color=color) # residues 
    return res

def decorate_res(ax,t,ey,rm,rM):
    """
    sets limits, writes x_label, y_label, draws 1-, 2-std lines 

    input::

        ax,     axis handle
        t,ey,   time, std
        rm,rM   residue limits
    
    output::

        handles to +1 -1 +2 -2 std ines
    """

    from matplotlib.pyplot import rcParams

    prop_cycle = rcParams['axes.prop_cycle']
    color = prop_cycle.by_key()['color']
    linesp, = ax. plot(t,ey,'-',lw=1.0,alpha=0.3,zorder=2,color=color[1]) # residues
    linesm, = ax. plot(t,-ey,'-',lw=1.0,alpha=0.3,zorder=2,color=color[1]) # residues
    line2sp, = ax. plot(t,2*ey,'-',lw=1.0,alpha=0.3,zorder=2,color=color[2]) # residues
    line2sm, = ax. plot(t,-2*ey,'-',lw=1.0,alpha=0.3,zorder=2,color=color[2]) # residues
    ax.plot([0,t.max()],[0.,0.],'k-',lw=0.5,alpha=0.3,zorder=0) # zero line
    ax.set_xlim(0,t.max())
    ax.set_ylim(rm,rM)
    ax.set_ylabel('Residues')
    ax.set_xlabel(r'Time [$\mu$s]')
    return linesp, linesm, line2sp, line2sm

def decorate_res_late(ax,t,ey,rm,rM):
    """
    sets limits, writes x_label, y_label, draws 1-, 2-std lines 

    input::

        ax,     axis handle
        t,ey,   time, std
        rm,rM   residue late limits
    
    output:
    
        handles to +1 -1 +2 -2 std lines            
    """    
    from matplotlib import ticker
    from matplotlib.pyplot import rcParams

    prop_cycle = rcParams['axes.prop_cycle']
    color = prop_cycle.by_key()['color']
    linespl, = ax. plot(t,ey,'-',lw=1.0,alpha=0.3,zorder=2,color=color[1]) # residues
    linesml, = ax. plot(t,-ey,'-',lw=1.0,alpha=0.3,zorder=2,color=color[1]) # residues
    line2spl, = ax. plot(t,2*ey,'-',lw=1.0,alpha=0.3,zorder=2,color=color[2]) # residues
    line2sml, = ax. plot(t,-2*ey,'-',lw=1.0,alpha=0.3,zorder=2,color=color[2]) # residues
    ax.plot([t[0],t.max()],[0.,0.],'k-',lw=0.5,alpha=0.3,zorder=0) # zero line
    ax.set_xlim(t[0],t.max())
    ax.set_ylim(rm,rM)
    ax.yaxis.set_major_formatter(ticker.NullFormatter())# 
    ax.set_xlabel(r'Time [$\mu$s]')
    return linespl, linesml, line2spl, line2sml

def plot_txt(ax,model,nu_fit,nu_early,nu_late,chi_fit,chi_early,chi_late,fgroup,bgroup,alpha,ylim):
    """
    write stuff at top right, returns 1 [None padded or + 2 text handles] (9 items)

    input:

        ax
        nu_fit, nu_early, nu_late: dofs
        chi_fit, chi_early, chi_late: reduced chi2
        fgroup, bgroup, alpha: fit group
        ylim: data ylim 

    background:: 

        white for fit
        color[0] for data, data_early
        color[2] for data_late 
    """

    from scipy.special import gammainc 
    from scipy.stats import norm, chi2
    from numpy import linspace, where
    from matplotlib.pyplot import rcParams
    from datetime import datetime


    prop_cycle = rcParams['axes.prop_cycle']
    color = prop_cycle.by_key()['color']
    dylim = ylim[1]-ylim[0]
    dyl = dylim/20
    transalpha = 0.5
    pad = 3
    xtxt = -4.5
    dx = 1.0

    mm = round(nu_fit/4)
    hb = linspace(-mm,mm,2*mm+1)
    cc = gammainc((hb+nu_fit)/2,nu_fit/2) # muchi2cdf(x,nu) = gammainc(x/2, nu/2);
    lc = 1+hb[min(list(where((cc<norm.cdf(1))&(cc>norm.cdf(-1))))[0])]/nu_fit
    hc = 1+hb[max(list(where((cc<norm.cdf(1))&(cc>norm.cdf(-1))))[0])]/nu_fit
    
    string1 = 'F-B: {} - {}\n'.format(fgroup,bgroup)
    string1 += r'$\alpha=$ {:.4f}'.format(alpha)
    string1 += '\n'
    string1 += r'$\chi^2_r=$ {:.3f}'.format(chi_fit)
    string1 += '\n ({:.2f}-{:.2f})\n{:.1f} dof'.format(lc,hc,nu_fit)
    text1 = ax.text(xtxt,ylim[0]+0.55*dylim,string1,bbox={'facecolor': 'white', 'pad': pad}) 
    ax.axis('off')
    ax.set_ylim(ylim)
    now = datetime.now()
    dt_string = now.strftime("%d/%m/%Y %H:%M:%S")
    if chi_late is None:
        text5 = ax.text(xtxt-dx,ylim[0]+dyl,dt_string,fontsize='small')
    if chi_late is not None: 
        mm = round(nu_early/4)
        hb = linspace(-mm,mm,2*mm+1)
        cc = gammainc((hb+nu_early)/2,nu_early/2) # muchi2cdf(x,nu) = gammainc(x/2, nu/2);
        lce = 1+hb[min(list(where((cc<norm.cdf(1))&(cc>norm.cdf(-1))))[0])]/nu_early
        hce = 1+hb[max(list(where((cc<norm.cdf(1))&(cc>norm.cdf(-1))))[0])]/nu_early
        string2 = r'$\chi^2_e$ = {:.3f}'.format(chi_early)+'\n({:.2f}-{:.2f})'.format(lce,hce) 
        mml = round(nu_late/4)
        hbl = linspace(-mml,mml,2*mml+1)
        ccl = gammainc((hbl+nu_late)/2,nu_late/2) # muchi2cdf(x,nu) = gammainc(x/2, nu/2);
        lcl = 1+hbl[min(list(where((ccl<norm.cdf(1))&(ccl>norm.cdf(-1))))[0])]/nu_late
        hcl = 1+hbl[max(list(where((ccl<norm.cdf(1))&(ccl>norm.cdf(-1))))[0])]/nu_late
        string3 = r'$\chi^2_l$ = {:.3f}'.format(chi_late)+'\n({:.2f}-{:.2f})'.format(lcl,hcl) 
        text2 = ax.text(xtxt,ylim[0]+0.28*dylim,string2,
                        bbox={'facecolor': color[0], 'alpha': transalpha, 'pad': pad})
        dyl = dylim/50
        text3 = ax.text(xtxt,ylim[0]+dyl,string3,bbox={'facecolor': color[2], 'alpha': transalpha, 'pad': pad})
        text4 = ax.text(xtxt+dx/2,ylim[0]+dylim-2*dyl,model+' fit')

        return text1, lc, hc, text2, lce, hce, text3, lcl, hcl

    return text1, lc, hc, None, None, None, None, None, None

def plot_chi2(ax,dy_fit,nu_fit,dy_early,w_early,dy_late,w_late):
    """
     histogram of chi2 distrib, returns 1 histo, bar, bottom handles, [None padded or + 2 histo, bar handles]

    input::

        ax, axis    handle
        dy_fit,     normalized deviation for fit, on fi-range
        dy,         normalized deviation for y, plot (full range or early)
        w_plot,     n_dof(fit)/n_dof(data_plot)*data_plot.shape[0]
        dy_late,    normalized deviation for y_late, plot (late)  or None
        w_late,     n_dof(fit)/n_dof(data_plot)*data_plot.shape[0] or None
    """

    from numpy import linspace, ndarray, histogram
    from scipy.stats import norm
    from matplotlib import ticker
    from matplotlib.pyplot import rcParams
    import matplotlib.path as path
    import matplotlib.patches as patches

    prop_cycle = rcParams['axes.prop_cycle']
    color = prop_cycle.by_key()['color']
    alpha = 0.5
    ########################
    # chi2 distribution: fit
    ########################
    xbin = linspace(-5.5,5.5,12)
    # ax_fit[(1,-1)].set_ylim(0, 1.15*nhist.max())
    #nhist = ax.hist(dy_fit[0],xbin,rwidth=0.9,fc='w',ec='k',lw=0.7)
    nhistf,_ = histogram(dy_fit,xbin) # fc, lw, alpha set in patches
    vertf, codef, bottom, xlim = set_bar(nhistf,xbin) # fc, lw, alpha set in patches
    barpathf = path.Path(vertf, codef)
    patchfit = patches.PathPatch(barpathf,ec='k', facecolor='w', alpha=alpha,lw=0.7,zorder=2)
    ax.add_patch(patchfit)  #hist((yfit-ffit)/eyfit,xbin,rwidth=0.9,fc='w',ec='k',lw=0.7)
    ax.set_xlim(xlim[0],xlim[1])
    
    #########################################
    # chi2 distribution: plots, scaled to fit
    #########################################
    if isinstance(dy_late,ndarray):
        nhistl,_ = histogram(dy_late,xbin,weights=w_late)
        vertl, codel,_,_ = set_bar(nhistl,xbin) # fc, lw, alpha set in patches
        barpathl = path.Path(vertl, codel)
        patchlate = patches.PathPatch(barpathl, ec=color[2], facecolor=color[2], alpha=alpha,lw=0.7)
        ax.add_patch(patchlate)  #hist((yfit-ffit)/eyfit,xbin,rwidth=0.9,fc='w',ec='k',lw=0.7)
        nhiste,_ = histogram(dy_early,xbin,weights=w_early)
        # ],weights=w_early[0],rwidth=0.9,fc=color[0],alpha=alpha)
        verte, codee,_,_ = set_bar(nhiste,xbin) # fc, lw, alpha set in patches
        barpathe = path.Path(verte, codee)
        patchearly = patches.PathPatch(barpathe, ec=color[0], facecolor=color[0], alpha=alpha,lw=0.7)
        ax.add_patch(patchearly)  #hist((yfit-ffit)/eyfit,xbin,rwidth=0.9,fc='w',ec='k',lw=0.7)
    ###############################
    # chi2 dist theo curve & labels 
    ###############################
    xh = linspace(-5.5,5.5,23)
    yh = norm.cdf(xh+1)-norm.cdf(xh)
    ax.plot(xh+0.5,nu_fit*yh,'-',color=color[1])
    ax.set_xlabel(r"$\sigma$")
    ax.yaxis.set_major_formatter(ticker.NullFormatter())
    ax.set_xlim([-5.5, 5.5])
    if isinstance(dy_late,ndarray):
        return vertf, nhistf, bottom, xbin, vertl, nhistl, verte, nhiste
    else:
        return vertf, nhistf, bottom, xbin, None, None, None, None

def set_bar(n,b):
    """
    service to animate histograms

    extracted from matplotlib animate histogram example
    
    called in mufitplot plot_chi2
    """

    from numpy import array, zeros, ones
    import matplotlib.path as path

    # get the corners of the rectangles for the histogram
    left = array(b[:-1])
    right = array(b[1:])
    bottom = zeros(len(left))
    top = bottom + n
    nrects = len(left)

    # here comes the tricky part -- we have to set up the vertex and path
    # codes arrays using moveto, lineto and closepoly

    # for each rect: 1 for the MOVETO, 3 for the LINETO, 1 for the
    # CLOSEPOLY; the vert for the closepoly is ignored but we still need
    # it to keep the codes aligned with the vertices
    nverts = nrects*(1 + 3 + 1)
    verts = zeros((nverts, 2))
    codes = ones(nverts, int) * path.Path.LINETO
    codes[0::5] = path.Path.MOVETO
    codes[4::5] = path.Path.CLOSEPOLY
    verts[0::5, 0] = left
    verts[0::5, 1] = bottom
    verts[1::5, 0] = left
    verts[1::5, 1] = top
    verts[2::5, 0] = right
    verts[2::5, 1] = top
    verts[3::5, 0] = right
    verts[3::5, 1] = bottom
    xlim = [left[0], right[-1]]
    return verts, codes, bottom, xlim


def display_anim(anima, run_title, init_anima, delay, out, fig):
    """hart of animation"""

    import matplotlib.animation as animation
    from IPython.display import display

    paused = False

    anim = animation.FuncAnimation(
        fig, anima,
        frames=range(len(run_title)),
        init_func=init_anima,
        interval=delay,
        repeat=True,
        blit=False,
    )

    fig._my_anim = anim # VERY IMPORTANT!!

    fig.canvas.toolbar_visible = False
    fig.canvas.header_visible = False
    fig.canvas.footer_visible = False

    def toggle_pause(event):
        """toggle start stop animatin with mouse click"""

        nonlocal paused
        if paused:
            anim.event_source.start()
        else:
            anim.event_source.stop()
        paused = not paused
        fig.canvas.draw_idle()

    fig.canvas.mpl_connect('button_press_event', toggle_pause)

    if out is not None:
        with out:
            display(fig.canvas)
    #else:
    #    P.show(block=False)

    return anim

# DOCGROUPS csv plot

def plot_csv_errorbars(file_csv, x_name, panels, fig=None):
    """
    Plot selected CSV columns with errors from their following columns.

    panels[row][column] contains the selected Y column names.
    Returns the figure, reusing it when possible.
    """
    from csv import reader
    from numpy import genfromtxt, isfinite, nan
    from matplotlib.pyplot import figure, fignum_exists
    from os.path import basename
    from re import sub

    def clean_label(name):
        # Remove prefixes such as "5.", "5 " or "#0.".
        name = sub(
            r'^\s*#?\d+(?:\.\s*|\s+)', '', name
        ).strip()

        # Normalize the sigma spelling and literal Unicode identifiers.
        name = name.replace(r'\sigmas', r'\sigma')
        for code, symbol in (
            ('U+039B', 'Λ'),
            ('U+03BB', 'λ'),
            ('U+03C3', 'σ'),
        ):
            name = name.replace(code, symbol)

        return name

    decay_prefixes = (
        'λ', 'σ', 'Λ',
        r'$\lambda', r'$\sigma', r'$\Lambda',
    )


    with open(file_csv, newline='', encoding='utf-8-sig') as source:
        columns = [name.strip() for name in next(reader(source))]

    x_index = columns.index(x_name)
    needed = {x_index}
    selections = []

    for row, panel_row in enumerate(panels):
        for column, names in enumerate(panel_row):
            for name in names:
                index = columns.index(name)
                selections.append((row, column, name, index))
                needed.add(index)

                if clean_label(name) != 'chi2_r':
                    if index + 1 >= len(columns):
                        raise ValueError(
                            f'No following error column for {name}'
                        )
                    needed.add(index + 1)

# Read only the required numeric columns.
    needed = sorted(needed)
    data = genfromtxt(
        file_csv,
        delimiter=',',
        skip_header=1,
        usecols=needed,
        filling_values=nan,
        ndmin=2,
        encoding='utf-8-sig',
        loose=False,
    )
    column_data = {
        index: data[:, position]
        for position, index in enumerate(needed)
    }
    x = column_data[x_index]

    # Validate all curves before creating or clearing the figure.
    curves = []

    for row, column, name, index in selections:
        y = column_data[index]
        valid = isfinite(x) & isfinite(y)
        error = None

        if clean_label(name) != 'chi2_r':
            error = column_data[index + 1]
            valid &= isfinite(error)

            if (error[valid] < 0).any():
                raise ValueError(f'Negative uncertainties for {name}')

        if not valid.any():
            raise ValueError(f'No complete numeric points for {name}')

        curves.append((
            row, column, name,
            x[valid], y[valid],
            error[valid] if error is not None else None,
        ))

    nrows, ncols = len(panels), len(panels[0])

    # A previously closed figure must be recreated.
    if fig is not None:
        number = getattr(fig, 'number', None)
        if (
            number is None
            or not fignum_exists(number)
            or figure(number) is not fig
        ):
            fig = None

    if fig is None:
        fig = figure(
            figsize=(4.5 * ncols, 3 * nrows),
            layout='tight',
        )
    else:
        fig.clear()
        fig.set_size_inches(4.5 * ncols, 3 * nrows)

    axes = fig.subplots(
        nrows, ncols,
        sharex=True,
        squeeze=False,
    )

    for row, column, name, xx, yy, ee in curves:
        ax = axes[row, column]
        label = clean_label(name)

        if ee is None:
            ax.plot(xx, yy, 'o', label=label)
        else:
            ax.errorbar(
                xx, yy, yerr=ee,
                fmt='o', capsize=2, label=label,
            )

    for row, panel_row in enumerate(panels):
        for column, names in enumerate(panel_row):
            ax = axes[row, column]
            labels = [clean_label(name) for name in names]

            if all(label.startswith('B') for label in labels):
                ax.set_ylabel('Field[mT]')

            elif all(label.startswith(decay_prefixes) for label in labels):
                ax.set_ylabel(r'Decay rates [$\mu$s$^{-1}$]')

            ax.legend()

    for ax in axes[-1]:
        ax.set_xlabel(clean_label(x_name))

    fig.suptitle(basename(file_csv))
    fig.canvas.draw_idle()

    return fig

def plot_stacked_fits(the_fit, run_indices, group_indices,
                      tup, offset=0.1, fig=None):
    """Plot selected asymmetries and fits with offsets and scan labels."""

    from numpy import asarray, atleast_2d, isfinite, mean
    from matplotlib.pyplot import figure, fignum_exists
    from difflib import SequenceMatcher
    from re import match
    from mujpy.tools.tools import get_title

    suite = the_fit.suite
    model = the_fit.the_model

    run_indices = tuple(run_indices)
    group_indices = tuple(group_indices)
    nruns = suite.nruns
    ngroups = len(suite.groups)

    if not run_indices or not group_indices:
        raise ValueError('Select at least one run and one group.')

    if any(k < 0 or k >= nruns for k in run_indices):
        raise ValueError('A selected run is outside the fitted suite.')

    if any(k < 0 or k >= ngroups for k in group_indices):
        raise ValueError('A selected group is outside the fitted suite.')

    start, stop, pack = tup

    if not (0 <= start < stop <= len(suite.time)) or pack < 1:
        raise ValueError(
            'Range must satisfy 0 <= start < stop <= number of bins, '
            'with pack >= 1.'
        )

    if pack > stop - start:
        raise ValueError('Packing exceeds the selected range.')

    if not isfinite(offset):
        raise ValueError('Y offset must be finite.')

    # Prepare the full suite before selecting run/group pairs.
    model._rebin_(tup, the_fit.lastfits)

    t = asarray(model._x_)
    y = atleast_2d(model._y_)
    e = atleast_2d(model._e_)
    f = atleast_2d(model._add_plot_(t, the_fit.lastfits))

    if t.ndim != 1:
        raise ValueError(f'Expected 1-D time, got shape {t.shape}.')

    expected = (nruns * ngroups, t.size)

    if any(a.shape != expected for a in (y, e, f)):
        raise ValueError(
            f'Expected data, errors and theory of shape {expected}; '
            f'got {y.shape}, {e.shape}, {f.shape}.'
        )

    pairs = [
        (krun, kgroup)
        for krun in run_indices
        for kgroup in group_indices
    ]
    rows = [krun * ngroups + kgroup for krun, kgroup in pairs]

    y, e, f = y[rows], e[rows], f[rows]

    # Extract the numeric value and its unit from run metadata.
    def value_and_unit(text):
        result = match(
            r'\s*([-+]?(?:\d+(?:\.\d*)?|\.\d+)'
            r'(?:[eE][-+]?\d+)?)\s*(.*?)\s*$',
            str(text),
        )
        if result is None:
            raise ValueError(f'Cannot read metadata value: {text!r}')

        return float(result.group(1)), result.group(2)

    scan = getattr(the_fit, 'scan', None) or 'Run #'
    scan_kind = scan[0]
    scan_kind = str(scan_kind).strip().upper()

    def scan_label(krun):
        run = suite._the_runs_[krun][0]

        if scan_kind == 'T':
            temperature, unit = value_and_unit(run.get_temp())
            if unit != 'K':
                raise ValueError(f'Unexpected temperature unit: {unit!r}')
            return f'T={temperature:.1f}K'

        if scan_kind == 'B':
            field, unit = value_and_unit(run.get_field())
            conversion = {'G': 0.1, 'mT': 1.0, 'T': 1000.0}

            if unit not in conversion:
                raise ValueError(f'Unexpected field unit: {unit!r}')

            return f'B={field * conversion[unit]:.1f}mT'

        numbers = '+'.join(str(n) for n in suite.runs[krun])
        return f'#{numbers}'

    labels = [scan_label(krun) for krun, kgroup in pairs]

    # Retain common title words in their original order.
    titles = [
        get_title(suite._the_runs_[krun][0]).split()
        for krun in run_indices
    ]
    common = titles[0]

    for words in titles[1:]:
        matcher = SequenceMatcher(None, common, words, autojunk=False)
        common = [
            word
            for block in matcher.get_matching_blocks()
            for word in common[block.a:block.a + block.size]
        ]

    common_title = ' '.join(common)

    group_labels = [
        f"{suite.groups[k]['forward']} - {suite.groups[k]['backward']}"
        for k in group_indices
    ]
    group_text = (
        'Group ' if len(group_labels) == 1 else 'Groups '
    ) + '; '.join(group_labels)

    title = ' | '.join(
        text for text in (common_title, group_text) if text
    )

    # Reuse the figure while its window remains registered.
    if fig is not None:
        number = getattr(fig, 'number', None)

        if (
            number is None
            or not fignum_exists(number)
            or figure(number) is not fig
        ):
            fig = None

    if fig is None:
        fig = figure(figsize=(6, 6), layout='tight')
    else:
        fig.clear()

    ax = fig.subplots()
    annotations = []

    # Position each annotation at the average of the final 10% of its fit.
    tail = max(1, t.size // 10)

    for k, label in enumerate(labels):
        displacement = k * offset

        line, = ax.plot(t, f[k] + displacement)
        color = line.get_color()

        ax.errorbar(
            t,
            y[k] + displacement,
            yerr=e[k],
            fmt='.',
            markersize=3,
            elinewidth=0.8,
            color=color,
        )

        annotation = ax.annotate(
            label,
            xy=(t[-1], mean(f[k, -tail:]) + displacement),
            xytext=(8, 0),
            textcoords='offset points',
            ha='left',
            va='center',
            fontsize=12,
            color=color,
            annotation_clip=False,
        )

        # Reserve horizontal space explicitly below.
        annotation.set_in_layout(False)
        annotations.append(annotation)

    ax.set_xlabel(r'Time [$\mu$s]', fontsize=14)
    ax.set_ylabel('Asymmetry + offset', fontsize=14)
    ax.tick_params(axis='both', labelsize=12)
    ax.margins(x=0.01, y=0.03)
    fig.suptitle(title, fontsize=14)

    # Measure the annotations and extend X only enough to contain them.
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()

    label_width = max(
        annotation.get_window_extent(renderer).width
        for annotation in annotations
    )
    reserved_width = label_width + 16
    axes_width = ax.get_window_extent(renderer).width

    if reserved_width < axes_width:
        left = ax.get_xlim()[0]
        right = left + (
            (t[-1] - left) / (1 - reserved_width / axes_width)
        )
        ax.set_xlim(left, right)

    fig.canvas.draw_idle()
    return fig

def plot_detectors(records, bin_range=None,
                   title='Detector histograms', fig=None, ncols=3,
                   series=None):
    """Plot detector histograms, optionally overlaying several datasets."""

    from math import ceil
    from numpy import arange, asarray
    from matplotlib.pyplot import figure, fignum_exists

    if not records:
        raise ValueError('No detector plot data are available.')

    if ncols < 1:
        raise ValueError('ncols must be positive.')

    if bin_range is not None:
        start, stop = bin_range
        if not (0 <= start < stop):
            raise ValueError(
                'Bin range must satisfy 0 <= start < stop.'
            )

    # Default: the single dataset collected by promptfit.
    if series is None:
        series = [{
            'label': '',
            'histograms': [record['histo'] for record in records],
            'show_fit': True,
        }]

    if not series:
        raise ValueError('Select at least one run.')

    if any(len(item['histograms']) != len(records) for item in series):
        raise ValueError('Datasets have different detector counts.')

    # Prepare and validate everything before clearing the figure.
    prepared = []

    for counter, record in enumerate(records):
        traces = []

        for item in series:
            histo = asarray(item['histograms'][counter])

            start, stop = (
                record['window'] if bin_range is None else bin_range
            )
            start = max(0, int(start))
            stop = min(len(histo), int(stop))

            if start >= stop:
                raise ValueError(
                    'The selected range does not overlap a histogram.'
                )

            traces.append((item, histo, start, stop))

        prepared.append((record, traces))

    ncols = min(ncols, len(records))
    nrows = ceil(len(records) / ncols)

    if fig is not None:
        number = getattr(fig, 'number', None)

        if (
            number is None
            or not fignum_exists(number)
            or figure(number) is not fig
        ):
            fig = None

    if fig is None:
        fig = figure(
            figsize=(3 * ncols, 2.5 * nrows),
            layout='tight',
        )
    else:
        fig.clear()

    axes = fig.subplots(nrows, ncols, squeeze=False)

    for ax, (record, traces) in zip(axes.flat, prepared):
        for item, histo, start, stop in traces:
            line, = ax.plot(
                arange(start, stop),
                histo[start:stop],
                '.',
                markersize=3,
                label=item['label'] or None,
            )

            if item.get('show_fit', False) and record.get('xf') is not None:
                xf = asarray(record['xf'])
                yf = asarray(record['yf'])
                inside = (xf >= start) & (xf < stop)

                ax.plot(
                    xf[inside],
                    yf[inside],
                    color=line.get_color(),
                )

        ax.text(
            0.04, 0.95,
            record['text'],
            transform=ax.transAxes,
            ha='left',
            va='top',
            fontsize=9,
        )
        ax.set_xlabel('Bin', fontsize=9)
        ax.tick_params(labelsize=8)
        ax.margins(x=0.02)

    for ax in list(axes.flat)[len(records):]:
        ax.set_visible(False)

    from matplotlib.offsetbox import (
        AnchoredOffsetbox, HPacker, TextArea,
    )

    handles, labels = axes[0, 0].get_legend_handles_labels()

    if labels:
        heading = [
            TextArea(title, textprops={'fontsize': 12}),
        ]

        for handle, label in zip(handles, labels):
            heading.append(
                HPacker(
                    children=[
                        TextArea(
                            '●',
                            textprops={
                                'color': handle.get_color(),
                                'fontsize': 12,
                            },
                        ),
                        TextArea(
                            label,
                            textprops={'fontsize': 12},
                        ),
                    ],
                    align='center',
                    pad=0,
                    sep=3,
                )
            )

        header = AnchoredOffsetbox(
            loc='upper center',
            child=HPacker(
                children=heading,
                align='center',
                pad=0,
                sep=10,
            ),
            frameon=False,
            pad=0,
            borderpad=0,
            bbox_to_anchor=(0.5, 0.99),
            bbox_transform=fig.transFigure,
        )
        header.set_in_layout(False)

        # Reserve the usual suptitle space for the coloured header.
        fig.suptitle(' ', fontsize=12)
        fig.add_artist(header)

    else:
        # Single-dataset promptfit usage retains its ordinary title.
        fig.suptitle(title, fontsize=12)

    fig.canvas.draw_idle()

    return fig

def plot_residues_fft(view, labels, title, frequency_range, fig=None):
    """Draw a prepared FFT view without FFT or phase calculations."""

    from matplotlib.pyplot import figure, fignum_exists

    if fig is not None:
        number = getattr(fig, 'number', None)

        if (
            number is None
            or not fignum_exists(number)
            or figure(number) is not fig
        ):
            fig = None

    if fig is None:
        fig = figure(figsize=(9, 5), layout='tight')
    else:
        fig.clear()

    ax = fig.subplots()

    for label, data, model in zip(
        labels, view['data'], view['model']
    ):
        line, = ax.plot(
            view['frequency'],
            data,
            label=label,
        )
        ax.plot(
            view['frequency'],
            model,
            '--',
            color=line.get_color(),
        )

    ylabel = {
        'real': 'Real amplitude [arb. units]',
        'imag': 'Imaginary amplitude [arb. units]',
        'power': 'Power [arb. units]',
    }[view['spectrum']]

    ax.set_xlabel('Frequency [MHz]', fontsize=13)
    ax.set_ylabel(ylabel, fontsize=13)
    ax.set_xlim(*frequency_range)
    ax.tick_params(labelsize=11)
    ax.legend(fontsize=9)

    ax.set_title(
        'Solid: partial residues; dashed: remaining model',
        fontsize=10,
    )
    fig.suptitle(title, fontsize=12)
    fig.canvas.draw_idle()

    return fig
