function wine = loadWine()
% LOADWINE  UCI Wine recognition data plus the metadata and story settings
% shared by every chapter: 178 wines, 13 chemical measurements, three
% cultivars.
%
%   wine.X                  178 x 13 raw measurements
%   wine.cultivar           178 x 1 cultivar label (1-3)
%   wine.names              display names of the 13 molecules
%   wine.keys               short identifiers used in the exported JSON
%   wine.units              units, where known ('' = not documented in the
%                           dataset)
%   wine.cultivarNames      names of cultivars 1-3
%   wine.dialMinR           molecules correlated at |r| >= dialMinR form a
%                           dial and move together (chapter 1)
%   wine.sliderMinAxisCorr  a molecule outside every dial gets its own
%                           slider only if it follows an axis of the map
%                           at least this closely: |r| (chapter 2)

dataFile = fullfile(fileparts(mfilename('fullpath')), '..', 'data', 'wine.data');
raw = readmatrix(dataFile, 'FileType', 'text');
wine.cultivar = raw(:,1);
wine.X = raw(:,2:14);

wine.names = {'Alcohol','Malic acid','Ash','Alcalinity of ash','Magnesium', ...
    'Total phenols','Flavanoids','Nonflavanoid phenols','Proanthocyanins', ...
    'Color intensity','Hue','OD280/OD315','Proline'};
wine.keys = {'alcohol','malicAcid','ash','ashAlcalinity','magnesium', ...
    'totalPhenols','flavanoids','nonflavanoidPhenols','proanthocyanins', ...
    'colorIntensity','hue','od280od315','proline'};
wine.units = {'% vol','','','','mg/L','','','','','','','','mg/L'};

% Cultivar names follow Forina et al. (1986), the source of the UCI data.
% Barolo is the wine made from the Nebbiolo grape.
wine.cultivarNames = {'Barolo','Grignolino','Barbera'};

wine.dialMinR = 0.5;
wine.sliderMinAxisCorr = 0.7;
end
