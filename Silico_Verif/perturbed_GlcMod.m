function outStruct = perturbed_GlcMod(amps, r2s, err)
%{
   Glucose model with perturbations to explore AMARES performance. Default
   r2s should be around 50 and default err should be 0.
%}



fields.Bounds = {'peakName',   'chemShift',   'linewidth', 'amplitude', 'phase', 'chemShiftDelta', 'amplitudeRatio'};
values.boundsCellArray = {
      'HDO',                    [-Inf, Inf],   [0,Inf],     [0,Inf],     [0,360],      [],                   [];     
      {'G1','G2','G3','G4'},    [-Inf,Inf],    [0,Inf],     [0,Inf],     [0,360],      [],                   []
};


%%
fields.IV = {'peakName',     'chemShift', 'linewidth', 'amplitude', 'phase'};
values.IVCellArray = {
                'HDO',        4.7-4.7,        r2s,        amps(2),      0;
      {'G1','G2','G3','G4'},  3.2-4.7,        r2s,        amps(1),      0
};


%%
fields.PK = {'peakName',     'multiplet',     'chemShiftDelta',        'amplitudeRatio',      'linewidthRatio', 'G_linewidth', 'G_amplitude', 'G_phase', 'G_chemShiftDelta', 'refPeak'};
values.PKCellArray = {
                    'HDO',        [],               [],                      [],                    [],              [],         [],            1,          [],                 []   ;
      {'G1','G2','G3','G4'},  [1,2,3,4],    [err,0.36,1.21,1.79],     [0.60,1.00,0.20,0.07], [0.73,1,0.78,0.46],     [],         [],            1,          [],                 []    
};


outStruct = AMARES.priorKnowledge.preparePriorKnowledge(fields, values);
end
