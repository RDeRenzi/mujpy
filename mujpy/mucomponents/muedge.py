from numpy import sqrt, pi, exp
import numpy as np

class muedge(object):
    def _init_(self,x,y,e=1):
        '''
        generic __init__ for all mufunction classes
        x, y, e are numpy arrays
        e is always defined, 
        either provided by the caller 
        or default to np.ones(x.shape[0])
        '''
        if x.shape[0]!=y.shape[0]:
            raise ValueError('x, y have different lengths')
        else:
            self.x = x
            self.y = y
        try: 
            if e==1:
                self.e = np.ones(x.shape[0])
        except:
            if e.shape[0]!=x.shape[0]:
                raise ValueError('x, e have different lengths')           
            else:
                self.e = e
    # ---- end generic __init__

    def f_old(self,t, t00, N, D):
        '''
        deprecated, left for reference. the original formula from Mathematica

        fit function for ISIS t0 fit on edge 
        see mulab function f=mathedge(t,N,Delta,TauPi,TauMu,t0)
        obtained from MuonBeamSimple.nb in Mathematica
        here time in musec (vs mulab in ns)
        '''
        tp = 0.026003 # mus    
        t0 = 0.82*tp-t00
        tm = 2.197 # mus 
        z = t + t0 + D/2 
        f = (6*N/(D**3*(tm-tp)))*\
             exp(-(((t+t0+D/2)*tm+(t+t0+D/2)*tp)/(tm*\
                                               tp)))*\
             ((-2*exp(((t+t0+D/2)*tm+D*tp)/(tm*tp))*\
             tm**2*(-D/2+tm)+\
             2*exp((D*tm+(t+t0+D/2)*tp)/(tm*tp))*\
             tp**2*(-(D/2)+tp)+\
             exp(((t+t0+D/2)*(tm+tp))/(tm*tp))*(tm-tp)*\
             (t**2+t0**2+2*t0*(t-tm-tp)-2*t*(tm+tp)+\
             2*(-(D**2/8)+tm**2+tm*tp+tp**2)))*\
             ((t+t0-D/2)>0)+\
             (2*exp((t+t0+D/2)/tp)*tm**2*(D/2+tm)-\
              2*exp((t+t0+D/2)/tm)*tp**2*(D/2+tp)-\
              exp(((t+t0+D/2)*(tm+tp))/(tm*tp))*(tm-tp)*\
              (t**2+t0**2+2*t0*(t-tm-tp)-2*t*(tm+tp)+\
              2*(-(D**2/8)+tm**2+tm*tp+tp**2)))*((t+t0+D/2)>0))
        return f

    def f(self, t, t00, N, D):
        """
        ISIS timing-edge model; all times in microseconds.
    
        Numerically rearranged from the Mathematica expression.
        Requires a strictly positive pulse width D.
        """
    
        if not np.isfinite(D) or D <= 0:
            raise ValueError("D must be finite and strictly positive")
    
        tp = 0.026003
        tm = 2.197
        t0 = 0.82 * tp - t00
    
        z = np.asarray(t, dtype=float) + t0 + D / 2
        half_D = D / 2
        value = np.zeros_like(z)
    
        def exp_remainder(x):
            """Compute exp(x) - 1 - x - x**2/2 accurately."""
            x = np.asarray(x, dtype=float)
            result = np.empty_like(x)
            small = np.abs(x) < 0.1
    
            # Series avoids subtracting nearly equal numbers near zero.
            u = x[small]
            term = u**3 / 6
            series = term.copy()
            for k in range(4, 11):
                term = term * u / k
                series += term
            result[small] = series
    
            u = x[~small]
            result[~small] = np.expm1(u) - u - u**2 / 2
            return result
    
        # Before the pulse: z <= 0, so value remains zero.
    
        # During the pulse.
        inside = (z > 0) & (z <= D)
        u = z[inside]
    
        value[inside] = (
            2 * tm**2 * (tm + half_D) * exp_remainder(-u / tm)
            - 2 * tp**2 * (tp + half_D) * exp_remainder(-u / tp)
        )
    
        # After the pulse.
        after = z > D
        elapsed = z[after] - D
    
        def tail(tau):
            d = D / tau
    
            # Stable evaluation of:
            # (tau + D/2)*exp(-D/tau) - (tau - D/2)
            coefficient = tau * (
                (1 + d / 2) * exp_remainder(-d) + d**3 / 4
            )
    
            return (
                2 * tau**2 * coefficient
                * np.exp(-elapsed / tau)
            )
    
        value[after] = tail(tm) - tail(tp)
    
        return (6 * N / (D**3 * (tm - tp))) * value

        
    def __call__(self,t00, N, D):
        '''
        chisquare, normalized if self.e was provided, unnormalized otherwise 
        '''
        return sum(((self.f(self.x, t00, N, D)-self.y)/self.e)**2)

