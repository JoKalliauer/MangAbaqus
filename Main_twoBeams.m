%#!/bin/rm
%university:TU Wien
 %#ok<*NOPTS>
 % close all
 clear model
 close all
 delete(findall(0,'type','figure','tag','TMWWaitbar'))
 set(0, 'DefaultFigureWindowState', 'normal');

  % there are following predefined test cases:
  modelprops.testcase = 'twoBeams_coupled';

  modelprops.length = 5;
  
  
  
  % possible types of analysis
  modelprops.typeofanalysis = 'KNL2'; modelprops.sigma=0; %[ Kt - EW * Kt0 ]
  modelprops.numofelm = 50;%
  
  %epsil = .02;  % finite difference step %epsil = 0.005;
  epsils={.02,.05};
  sortType = 'forwardJK'; % eigenvectors sorting type: 'none', 'forwards', 'backwards',  'forwardJK'
  %plotfig= [14,15,-14,900,902,906,908]; %#ok<*NBRAK>
  %plotfig=[35,976];
  %forcedeig = [3,4]; %1; % forced eigenvector number 'none' sorting
  plotfig=[14,7,24]; % tau
 
 
  %modelprops.lambda = 5*epsil; % do not go over snap-through point
  %modelprops.lambda = 0:epsil:2; %(0.78-4*epsil); % do not go over snap-through point 5*epsil:10*epsil:(0.78-4*epsil)
  %modelprops.epsilon = epsil;
  modelprops.loadfactor = 1;
  %
  
  modelprops.profil.tw= 8.6e-3;
  modelprops.forceAbaqus=0; %default: false
  modelprops.forcerun=0;
  modelprops.numofeigs=1;
  modelprops.allowComplex=true;
  main.closall=0;
  main.savefigures=1;
  modelprops.ask_delete=true;
  main.whichEV='k0_11'; % main.whichEV='bungle'; main.whichEV='Disp'; main.whichEV='Rot'; main.whichEV='wrap'; main.whichEV='Hyb'; main.whichEV='bungle_rKr';
  main.xBezug='P'; %n..normalisiert; d..differenz zut Refwert
  %main.rstabil=0.9999998;
  
  %modelprops.sigma=-.5;
  modelprops.followsigma=1;
  modelprops.sortJKeigval=-1; %1..closest to zero, -1 ..most negative one
  
  % modelprops.ask_delete=false; modelprops.forceAbaqus=true; modelprops.forcerun=true;
  eltypes={'B32OSH'};
  for l=1:numel(epsils)
   modelprops.epsilon = cell2mat(epsils(l));
    for i=1:numel(eltypes)
     elementtype = char(eltypes(i));
     [~,ecc,zecc]=eccfromU(.5)
     main.colorshift=i-1+(l-1)*numel(eltypes);
     [res,model] = Abaqus_single_run(modelprops,sortType,plotfig,[],main,[],zecc,elementtype);% (modelprops,sortType,plotfig,forcedeig,main,modelprops.numofelm,[],elementtype);
    end
  end

modelprops=rmfield(modelprops,'forceAbaqus');
