%#!
%university:TU Wien
%author of this script: Johannes Kalliauer(2020-2025)
%author of subprograms: Johannes Kalliauer(2020-2025), Michal Malendowski (2019-2020)
%created: ~2020

%% Last changes
%2025-01-xx modelprops.loadfactor = 0;

%% Code

 %#ok<*NOPTS>
 %clear
 close all
 delete(findall(0,'type','figure','tag','TMWWaitbar'))
  
 
  %[~,modelprops.ecc]=eccfromU(0.5)
  modelprops.ecc=0.0403316;
  modelprops.testcase = 'ec2CompressionBeam'; 

  
  modelprops.length = 5;
  
  eltypes={'B32OSH'};
 

  modelprops.typeofanalysis = 'KNL2'; %modelprops.sigma=0;
 
  sortType = 'none';  %sortType = 'none'; % eigenvectors sorting type: 'none', 'forwards', 'backwards','forwardJK'
  %plotfig=[2,14,15,19,35,45,976,977];
  %plotfig=[1:15,19,52,952];
  plotfig=[15,16,35,976,976.1,977];
  forcedeig = [1,2]; %1; % forced eigenvector number 'none' sorting

  
  modelprops.loadfactor = 1;
  
  modelprops.profil.tw= 8.6e-3;
  modelprops.forceAbaqus=0; %-1..returns error if not exist, 0..use old if exist, 1.. force new calc
  modelprops.forcerun=0; %0..use existing one, 0.5.. force run if last lambda smaller than requested, always fore a new calc.
  modelprops.allowComplex=1;%0..no complex, 1 also complex, 2 only complex
  main.closall=true;
  main.savefigures=0;
  main.check=0;
  main.colorshift=0;
  modelprops.ask_delete=true;
  main.rsame=NaN;%0.8;
  main.rstabil=NaN;%0.99999;
  main.whichEV='k0_11'; % main.whichEV='bungle'; 'Disp'; 'Rot'; 'wrap'; 'Hyb'; 'skip' ; 'k11' 'k0_11' '2023-12' '2023_12Hyb' '2023_12noHyb' '2023_12half'
  main.Normierung='k0_11'; % 'R1';  'rNCT_K0_r' ; 'rCT_K0_r' 'sqrtK_r' 'skip' 'k0_11'
  main.rho='R1'; % KtR1 R1 'A0R1' 
  
  %modelprops.MeterValue=1; %1000mm=1m=0.001km ;
  main.xBezug='1'; %n..normalisiert; d..differenz zut Refwert; 1...Abaqus-Lambda; s...Stepnumber; i..individual
  main.flipAxis=false;
  
  modelprops.sigma=0;
  modelprops.followsigma=1;
  modelprops.sortJKeigval=-1; %1..closest to zero, -1 ..most negative one
  
numofelms={2};


Exz={modelprops.ecc};modelprops.numofeigs=6;%min 7 EV

epsils={0.01}% nicht kleiner als 0.0005, weniger als 0.005 macht wenig sinn

%epsils={0.001}; lambda bis 2.5; [~,modelprops.ecc]=eccfromU(0.90) % Variante clueery 2025-04

for l=1:numel(epsils)
 modelprops.epsilon = cell2mat(epsils(l));
 modelprops.lambda = 0:modelprops.epsilon:max([1.3,20*modelprops.epsilon])
 for k=1:numel(Exz)
  for j=1:numel(numofelms)
   modelprops.numofelm = cell2mat(numofelms(j));
   for i=1:numel(eltypes)
    elementtype = char(eltypes(i))
    main.colorshift=(i-1)+(j-1)*numel(eltypes)+(l-1)*numel(eltypes)*numel(numofelms);
    [res,model] = Abaqus_single_run(modelprops,sortType,plotfig,forcedeig,main,modelprops.numofelm,cell2mat(Exz(k)),elementtype);
    
   end
  end
 end
end

allFigures = findall(0,'Type','figure'); % find all figures
set(allFigures,'WindowState','normal'); % set the WindowState of all figures to normal
