from nexusformat.nexus import *
import numpy as np

class munxs2py():                        # defines the python class
    """Defines methods homogeneous to MuSR_td_PSI_bin and MusrRoot for nexus

    to explore a nsx file use, e.g.::

        from nexusformat.nexus import *
        import numpy as np
        with nxload('nxs/data/EMU00126645.nxs') as run:
            the_run = run

        the_run.__dir__() # contains 'file_name','run_data_1'
        the_run.run_data_1.__dir__() # contains 'title', 'detector_1'
        np.array(the_run.raw_data_1.detector_1.counts).shape # is (1,96,2048) 
        np.array(the_run.raw_data_1.detector_1.dead_time).shape # is (96,1) trustworthy?
        np.array(the_run.raw_data_1.detector_1.grouping) # is (96,1) 1 for forw 2 for back
        str(the_run.raw_data_1.title) #'RbV3Sb5_T=200_F=20.0' 
        str(the_run.raw_data_1.start_time) # '2024-07-11T10:38:27' 
        str(the_run.raw_data_1.end_time) # '2024-07-11T10:53:31' 
        the_run.raw_data_1.selog.__dir__() #parameters a long list of instrument and beam 
        int(the_run.raw_data_1.raw_frames)
        str(the_run.raw_data_1.run_number) # '126645'
        str(the_run.raw_data_1.name) # 'EMU'
        str(the_run.raw_data_1.instrument.detector_1.orientation) # 'L' for longitudinal?
        the_run.raw_data_1.experiment_identifier #2410449' 
        str(the_run.raw_data_1.seci_config) # 'OXF13_PR' 
        np.array(the_run.raw_data_1.selog.Temp_Sample.value_log.value)
        np.array(the_run.raw_data_1.selog.Temp_RBV.value_log.value) 
    """

    def __init__(self,path_filename):
        self.read_OK = self.read(path_filename)  # reads data

    def read(self,path_filename):
        """loads file at path_filename with nxload"""

        with nxload(path_filename) as run:
            try:
               	self.run = run
               	return True
            except:
                return False

    def _rbn(self,hist,nbin):
        """rebinned np.array hist (sums nbin contiguous bins)""" 

        return hist[:(hist.size//nbin)*nbin].reshape(hist.size//nbin,nbin).sum(axis=1)

    def Filename(self):
        """filename without path"""
        from os.path import split

        return self.run.file_name.split('\\')[-1]
        
    def readingOK(self):
        """True if nxload successful"""

        return self.read_OK

    def Show(self):
        """Return a formatted tree of the NeXus structure."""
    
        run = self.the_run  # Replace with your actual attribute name.
    
        branches = {
            (): list(run.__dir__()),
            ('raw_data_1',): list(run.raw_data_1.__dir__()),
            ('raw_data_1', 'instrument'): ['detector_1'],
            ('raw_data_1', 'instrument', 'detector_1'): ['counts'],
        }
    
        lines = ['the_run']
    
        def walk(node, path=(), prefix=''):
            names = branches.get(path, [])
    
            for i, name in enumerate(names):
                last = i == len(names) - 1
                connector = '└── ' if last else '├── '
                child_path = path + (name,)
                child = getattr(node, name)
    
                label = name
                if child_path == (
                    'raw_data_1', 'instrument', 'detector_1', 'counts'
                ):
                    label += f'  →  shape {tuple(child.shape)}'
    
                lines.append(prefix + connector + label)
    
                if child_path in branches:
                    extension = '    ' if last else '│   '
                    walk(child, child_path, prefix + extension)
    
        walk(run)
        return '\n'.join(lines)               

    def get_proposal_number(self):
        """proposal number string"""

        return f'RB{str(self.run.raw_data_1.experiment_identifier)}'
        
    def get_proposer(self):
        """PI name string"""

        return str(self.run.raw_data_1.user_1.name)
 
    def get_facility(self):
        """facility string"""

        return str(self.run.raw_data_1.instrument.source.name)

    def get_numberHisto_int(self):
        """number of histograms of the run, integer"""

        return int(np.array(self.run.raw_data_1.detector_1.counts).shape[1])
    
    def get_histoLength_bin(self):
        """histograms bin length, integer"""

        return int(np.array(self.run.raw_data_1.detector_1.counts).shape[2])
    
    
    def get_RedGreen_offsets(self):
        """list of integer offsets for REdGreen mode histo sets 
        
        example::

            a RedGreen experiment has 
                light off data in histos 0:8 named histo0, ..., histo7
                light on data in histos 8:16 named histo20, ..., histo27
            the output is [0,20]
       """
        return [int(self.run.raw_data_1.detector_1.period_index)-1] 
    
    def get_binWidth_us(self):
        """bin width in microseconds, float"""

        return float(self.run.raw_data_1.detector_1.raw_time[1])
    
    def get_binWidth_ns(self):
        """bin width in nanoseconds, float"""

        return float(self.run.raw_data_1.detector_1.raw_time[1]*1000)
    
    def get_histo_int(self,k_histo,nbin):
        """single integer count from histogram k_histo"""

        return int(self.run.raw_data_1.detector_1.counts[0,k_histo,nbin])

    def get_histo_vector(self,k_histo,binning=1):
        """integer counts np.array from histogram k_histo, rebinned"""

        if binning == 1:
            return np.array(self.run.raw_data_1.detector_1.counts[0,k_histo,:])
        else:
            return self._rbn(np.array(self.run.raw_data_1.detector_1.counts[0,k_histo,:]),binning)
    
    def get_histo_vector_no0(self,k_histo,binning=1):
        """float np.array from histogram k_histo, rebinned, with 0.1 replacing zero counts"""

        hist = np.array(self.run.raw_data_1.detector_1.counts[0,k_histo,:])
        if binning != 1:
            hist = self._rbn(hist,binning)
        return np.where(hist != 0, hist, 0.1)
    
    def get_histo_fromt0_vector(self,k_histo,binning=1,offset=0):
        """histogram k_histo of integer counts, np.array from self.get_t0_int+offset, rebinned"""

        hist = np.array(self.run.raw_data_1.detector_1.counts[0,k_histo,:])[self.get_t0_int(k_histo)+offset:]
        if binning == 1:
            return hist
        else:
            return self._rbn(hist,binning)

    def get_numberTemperature_int(self):
        """returns 1, number of T sensors"""

        return 1
    
    def get_temperatures_vector(self):
        """returns a np.array of ISIS temperature log values"""
 
        return np.array(self.run.raw_data_1.selog.Temp_Sample.value_log.value)
    
    def get_binWidth_ns(self):
        """bin width in nanoseconds"""

        return float(self.run.raw_data_1.instrument.detector_1.resolution)/1000.
  
    def get_binWidth_us(self):
        """bin width in microseconds"""

        return float(self.run.raw_data_1.instrument.detector_1.resolution)/1.e6
  
    def get_t0_int(self, k_histo=0):
        """index of bin containing t=0. IF you trust it""" 
 
        return int(self.run.raw_data_1.detector_1.time_zero)
        
    def get_t0_double(self, histogram=0):
        """t0 bin as a float?""" 

        return float(self.run.raw_data_1.detector_1.time_zero)


    def get_sample(self):
        """sample"""

        return str(self.run.raw_data_1.sample.name)

    def get_field_str(self):
        """field value string, with unit""" 

        return str(self.run.raw_data_1.sample.magnetic_field)+str(self.run.raw_data_1.sample.magnetic_field.units[0])

    def get_field(self):
        """field value, float""" 

        return float(self.run.raw_data_1.sample.magnetic_field)

    def get_orient(self):
        """orientation, string"""    

        return str(self.run.raw_data_1.sample.shape)

    def get_temp(self):
        """temperature, string"""

        return str(self.run.raw_data_1.sample.temperature)+str(self.run.raw_data_1.sample.temperature.units[0])

    def get_eventsHisto_vector(self):
        """array of detector total counts"""

        return np.array(self.run.raw_data_1.detector_1.counts)[0].sum(axis=1)

    def get_runNumber_int(self):
        """run number, integer"""

        return int(self.run.raw_data_1.run_number)

    def get_timeStart_vector(self):
        """timeStart, run start ['yyyy-mm-dd','hh:mm:ss'], list of strings"""
       
        return str(self.run.raw_data_1.start_time).split('T')
      
    def get_timeStop_vector(self):
        """timeStop, run stop ['yyyy-mm-dd','hh:mm:ss'], list of strings"""
 
        return str(self.run.raw_data_1.end_time).split('T')

    def get_comment(self):
        """comment, string"""

        return str(self.run.raw_data_1.notes)
