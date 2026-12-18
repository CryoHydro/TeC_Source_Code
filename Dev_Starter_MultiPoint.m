%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%% TETHYS-CHLORIS(T&C) - ADVANCED HYDROLOGICAL MODEL%%%%%%%%%%%
%%%%%%%%%%%%%%         MULTIPOINT SCALE MODEL                   %%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%% AUTHOR INFO AND STUDY SITE
%==========================================================================
%{
Created on 1st December 2025
Author: Catriona Fyffe
Original code: MAXIMILIANO RODRIGUEZ and Achille Jouberton

Code explanation: 
This code launches the Point Scale version of TC model.
%}

%Note 23...... is x/Lon in UTM and 89....... is y/Lat in UTM
% Latitute is -9......... and Longitute is -77.......
%==========================================================================
%% CLEAR WORKSPACE
%==========================================================================
clc; clear;

%% 1. SITE SETUP
%==========================================================================
% Site folder, given here OR in the HPC job script (the job script wins):
%   Site_Dir : working directory = the site folder, which contains the inputs
%              Parameters/, GeoData/, Forcing/ and Clusters/
% The folder name can be anything (e.g. Pasterze_250m): the site name (site_name) is
% read from CONFIG_vals.Site_name in <Site_Dir>/Parameters/Site_Config_TC.m (section 2).
%
% In an HPC job script (bash), before starting matlab:
%   export TC_SITE_DIR=/path/to/TC_setups/Kyzylsu

Site_Dir = 'B:\home\Projects\MountAInWater\Modelling\TC_setups\Pasterze'; % Working directory (site folder)

% Value from the job script, if given there (getenv returns '' when a variable is not set)
if ~isempty(getenv('TC_SITE_DIR')); Site_Dir = getenv('TC_SITE_DIR'); end

if isempty(Site_Dir)
    error('Site_Dir must be set in section 1 of the launcher, or with TC_SITE_DIR in the job script')
elseif ~isfolder(Site_Dir)
    error('Site folder (Site_Dir) not found: %s', Site_Dir)
end
fprintf('Site folder: %s\n', Site_Dir);

% Choose point or multipoint
%--------------------------------------------------------------------------
IniCond.mode = "point";

% if point mode, then select the point
selected_ID = 5; % ID of the point in <site_name>_POINTS.csv (only if running on laptop, SLURM can be used to state when using HPC) 

%% 2. CONFIGURATION
%==========================================================================
% Config file: plain MATLAB script that defines the structure CONFIG_vals.
% By default <Site_Dir>/Parameters/Site_Config_TC.m. Another config of the same site
% (e.g. to run several configs in parallel on the HPC) can be chosen in the job script:
%   export TC_CONFIG=Site_Config_Run03.m           (file name: searched in <Site_Dir>/Parameters/)
%   export TC_CONFIG=/path/to/Site_Config_Run03.m  (or a full path)
Directories.config = getenv('TC_CONFIG');

if isempty(Directories.config)
    Directories.config = fullfile(Site_Dir,'Parameters','Site_Config_TC.m'); % default config
elseif isempty(fileparts(Directories.config))
    Directories.config = fullfile(Site_Dir,'Parameters',Directories.config); % file name only: in the site's Parameters/
end
if ~isfile(Directories.config); error('Config file not found: %s', Directories.config); end

fprintf('Config file: %s\n', Directories.config);
run(Directories.config); % defines CONFIG_vals

% Site name: from the config (used in file names, e.g. <site_name>_POINTS.csv, and in outputs)
if ~isfield(CONFIG_vals,'Site_name') || isempty(CONFIG_vals.Site_name)
    error('CONFIG_vals.Site_name is not set in the config: %s', Directories.config)
end
site_name = char(CONFIG_vals.Site_name);
fprintf('Site name: %s\n', site_name);

% Folder of the T&C code (REPO_Dir). First found of:
%   1. job script: export TC_REPO_DIR=/path/to/TeC_Source_Code
%   2. config:     CONFIG_vals.REPO_Dir
%   3. the folder of this launcher (it normally sits in the repository)
%   4. the current folder (when the code is pasted in the command window, case 3 is empty)
REPO_Dir = getenv('TC_REPO_DIR');
if isempty(REPO_Dir) && isfield(CONFIG_vals,'REPO_Dir'); REPO_Dir = CONFIG_vals.REPO_Dir; end
if isempty(REPO_Dir); REPO_Dir = fileparts(mfilename('fullpath')); end
if isempty(REPO_Dir); REPO_Dir = pwd; end
if ~isfolder(fullfile(REPO_Dir,'T&C_Code')); error('REPO_Dir is not the T&C repository (no T&C_Code folder): %s', REPO_Dir); end
fprintf('T&C code: %s\n', REPO_Dir);

IniCond.DeltaGMT = CONFIG_vals.DeltaGMT; % Define change from GMT
IniCond.run_folder = CONFIG_vals.Run_Folder; % Define folder to save outputs
IniCond.SITE = site_name;

%% 2.1 Model structure choices
%--------------------------------------------------------------------------
% Forcing: CONFIG_vals.forc_function, same setting as the distributed launcher.
% The multipoint version supports two of them (OPT_Forcing is only used internally):
switch char(CONFIG_vals.forc_function)
    case 'forcing_station_lapse'; OPT_Forcing = 1; % one station + lapse rates
    case 'forcing_gridded';       OPT_Forcing = 2; % one forcing file per point
    otherwise
        error('forc_function = ''%s'' is not available in the multipoint launcher (forcing_station_lapse or forcing_gridded)', char(CONFIG_vals.forc_function))
end

OPT_Veg_Param = CONFIG_vals.OPT_Veg_Param; %Choose if vegetation parameters (for Ccrown, Cwat, Crock, Curb, Cbare) are one value per landcover type (1), or gridded and variable per landcover (2). 
%For 1 change the values in VPAR_T directly, for 2 provide the grids in the
%dtm_file. Note for 2 you still need the table to read the Veg_type names
%but the values are not used. 

%% 3. DIRECTORIES
%==========================================================================
% All paths are here
%==========================================================================

% Outputs: <Output_Dir>/PointScale/<Run_Folder>/, Output_Dir from the job script, else the
% config, else <Site_Dir>/Outputs. The PointScale level keeps these outputs apart from a
% distributed run that uses the same config (same Output_Dir and Run_Folder).
Output_Dir = fullfile(Site_Dir,'Outputs'); % Default case
if isfield(CONFIG_vals,'Output_Dir') && ~isempty(CONFIG_vals.Output_Dir); Output_Dir = CONFIG_vals.Output_Dir; end
if ~isempty(getenv('TC_OUTPUT_DIR')); Output_Dir = getenv('TC_OUTPUT_DIR'); end

Directories.save = [fullfile(Output_Dir,'PointScale',IniCond.run_folder) filesep]; % ends with a separator
fprintf('Outputs: %s\n', Directories.save);

% Sub-path for forcings
Directories.forc = fullfile(Site_Dir,'Forcing');

if OPT_Forcing == 1
    Directories.forc_meteo = fullfile(Directories.forc, CONFIG_vals.forc_meteo_file); meteo_name = CONFIG_vals.forc_meteo_name;
    ta_lapse_file = CONFIG_vals.ta_lapse_file;  ta_lapse_name = CONFIG_vals.ta_lapse_name; % These are lapse rates per hour and month, in a table with a column with hour, a column with month, and a column with lapse rates (positive values)
    pr_lapse_file = CONFIG_vals.pr_lapse_file;  pr_lapse_name = CONFIG_vals.pr_lapse_name; % This is a structure Pr_lapse(m).month where each month has a linear model
    Meteo_el = CONFIG_vals.Meteo_el; %Elevation of station, used if OPT_Forcing = 1
elseif OPT_Forcing == 2
    Directories.forc_meteo   = [fullfile(Directories.forc,'Clusters','biasCorrected') filesep]; % ends with a separator
    Directories.forc_meteoOD = [fullfile(Directories.forc,'Clusters','downscaled') filesep];
end

% Parameters
Directories.Vegpar = fullfile(Site_Dir,'Parameters','Parameters_TC.xlsx');
Directories.Optpar = fullfile(Site_Dir,'Parameters','Options_and_NoVegParams.xlsx');
Directories.VPAR = fullfile(Site_Dir,'Parameters','VPAR_T.xlsx');

% Preprocessing information
Directories.PreProc = [fullfile(Site_Dir,'GeoData',CONFIG_vals.PreProc_folder) filesep]; % ends with a separator
dtm_file = CONFIG_vals.dtm_file;

% Table of points, can be POI, CLUSTER or both
Directories.Points = fullfile(Site_Dir,'Clusters',[site_name '_POINTS.csv']);

% Dependencies
addpath(REPO_Dir); % Dev_run_Point_Pro, Multipoint_INIT_DEV, PARAMETERS_SOIL_DEV
addpath(genpath(fullfile(REPO_Dir,'Functions'))); % Additional functions
addpath(genpath(fullfile(Site_Dir,'Forcing'))); % Site forcing files (Ca_Data, lapse rates)
addpath(genpath(fullfile(REPO_Dir,'T&C_Code'))); % T&C source code
addpath(fullfile(REPO_Dir,'Forcing')); % Forcing steps common to all forcing options (forcing_*.m)

% Modelling period and time
%--------------------------------------------------------------------------
dateRun.start = CONFIG_vals.Run_StartDate;  % Starting point of the simulation - start on the first of the month
dateRun.end = CONFIG_vals.Run_EndDate; % Last timestep of the simulation 
Date = datetime(dateRun.start):hours(1):datetime(dateRun.end);
Date = Date'; dateRun.list = Date; 

dt=3600; %% [s]
dth=1; %% [h]
[YE,MO,DA,HO,MI,SE] = datevec(Date);
Datam(:,1) = YE; Datam(:,2)= MO; Datam(:,3)= DA; Datam(:,4)= HO;
clear YE MO DA HO MI SE

%% LOCATION OF OUTPUTS - CREATION OF FOLDERS
%==========================================================================

%% CHECK ALL ARE NEEDED!

if ~isfolder(Directories.save)
    disp('Folders do not exist for outputs. Creating new folders')
    mkdir(Directories.save); 
    mkdir([Directories.save '1_Hourly/']); 
    mkdir([Directories.save '2_Daily/']); 
    mkdir([Directories.save '3_Parameters/']); %Use this
    mkdir([Directories.save '4_INIT_COND/']); 
    mkdir([Directories.save '5_Env/']); 
    mkdir([Directories.save '6_POI_table/']); %Use this
addpath(genpath(Directories.save)); 
end

disp('Directories and folders done')

%% MODEL INPUTS
%==========================================================================

% Points of interest
%--------------------------------------------------------------------------
if ~isfile(Directories.Points); error('Points file not found: %s', Directories.Points); end
POI = readtable(Directories.Points); %import table with points info
UTM_zone = CONFIG_vals.UTM_zone;

%PLEASE NOTE: ELEV as taken in within this file and H_DEB, are those
%measured/stated at the site, not those extracted from the grid. Normally
%the extracted values are used except in specific use cases. 

% names of points
names = string(POI.NAME);
selected_point = string(POI.NAME(POI.ID==selected_ID)); %so choose selected point based on selected ID

%Choose point type (multipoint only)
if IniCond.mode == "multipoint"
    type = string(POI.TYPE);
    OPT_MPType = CONFIG_vals.OPT_MPType;
    if OPT_MPType == "POI"
        id_torun = type == "POI";
        names = names(id_torun);
    elseif OPT_MPType == "CLUSTER"
        id_torun = type == "CLUSTER";
        names = names(id_torun);
    end %If all then left as full list
end

% Parameters for vegetation
%--------------------------------------------------------------------------
%{
Here are the parameters of the model for vegetation.
opts check the format of the columns. 
Use opts to force all the columns with values to be numeric.
%}
%--------------------------------------------------------------------------
opts = detectImportOptions(Directories.Vegpar);
opts = setvartype(opts, [7:length(opts.VariableTypes)], 'double');
TT_par = readtable(Directories.Vegpar, opts);

% ==================================================================
%% LOAD SPATIAL DATA
%==========================================================================

% Load preprocessed data
%--------------------------------------------------------------------------
mm = load([Directories.PreProc dtm_file]); % Distributed maps pre-processing. Useful here to get the DTM and initial snow depth

% Central lat and lon Lat
%--------------------------------------------------------------------------
UTM_Y = mm.y(floor(length(mm.y)/2));
UTM_X = mm.x(floor(length(mm.x)/2));

[Lat, Lon] = utm2deg(UTM_X, UTM_Y, CONFIG_vals.UTM_zone_text);

% Extraction of DEM and features
%--------------------------------------------------------------------------
DTM = mm.DTM_orig; % Use the full DEM in case running POI outside of mask
DTM(isnan(DTM)) = 0; %%??

[m_cell,n_cell]=size(DTM);
num_cell=numel(DTM);

xllcorner = mm.xllcorner; %bottom corner
yllcorner = mm.yllcorner; %bottom corner
cellsize = mm.cellsize;
VEG_CODE = mm.VEG_CODE; 

%=========================================================================
%% MODEL PARAMETERS
%==========================================================================

%--------------------------------------
% 1. General options
%---------------------------------------

%Set numerical tolerances
OPT_Num.Opt_CR=                     optimset('TolFun',1);%,'UseParallel','always'); %Numerical tolerance for internal CO2 computation
OPT_Num.OPT_PH=                     odeset('AbsTol',0.01); %Numerical tolerance for internal Plant Hydraulic Volumes
OPT_Num.OPT_SM=                     odeset('AbsTol',0.05,'MaxStep',dth); %Numerical tolerance for soil moisture differential equations
OPT_Num.Opt_ST=                     optimset('TolFun',0.1);%,'UseParallel','always'); %Numerical tolerance for surface temperature computation
OPT_Num.Opt_ST2 =                   optimset('TolFun',0.1,'Display','off');
OPT_Num.OPT_STh=                    odeset('AbsTol',5e+3); %Numerical tolerance for heat transfer differential equations
OPT_Num.OPT_VD=                     odeset('AbsTol',0.05); %Numerical tolerance for carbon budget differential equations

%Load general options and parameters
OPT_PARAM = readtable(Directories.Optpar);
OP_vals = OPT_PARAM.Properties.VariableNames == "Value";
OP_vals_id = find(OP_vals);
%Turn values into a structure
OPT_PARAM_vals = OPT_PARAM(:,OP_vals_id);
OPT_PARAM_vals = rows2vars(OPT_PARAM_vals); %Swap around
OPT_PARAM_vals = OPT_PARAM_vals(:,2:end); %Just removed 'values' column
OPT_PARAM_vals.Properties.VariableNames = OPT_PARAM{:,1}; %Give variable names the parameter names
OPT_PARAM_vals = table2struct(OPT_PARAM_vals); %Ok can now get to values using a structure notation :)


%% PIXELS
%==========================================================================
% Construction of POI matrix with details of points.
%==========================================================================
% k = 10;
for k = 1:height(POI)
id_location = char(string(POI.NAME(k))); %id

y_coord = POI.Y(k); %Y - check as Shallap might be wrong!
x_coord = POI.X(k); %X

pos_col = floor((x_coord - xllcorner) / cellsize) + 1;
pos_row = floor((y_coord - yllcorner) / cellsize) + 1;

%ij = POI.idx(loc);
ij = sub2ind(size(DTM),pos_row, pos_col); % Location
[j, i] = ind2sub(size(DTM), ij); % Location

POI.ij(k) = ij; %This is the index for the NORMAL (or reshaped) grid. 
POI.i(k) = i; %Same as column
POI.j(k) = j; %Same as row

POI.Zbas(k) = DTM(j,i); % Altitude
end

%---------------------------------------------------------------------
% 2. Vegetation parameters
%--------------------------------------------------------------------------

%% Surface elevation for vegetation
%--------------------------------------------------------------------------
% Here, note that it is needed to define the starting point of the data in
% the excel file. In this case it is from column 7 to the end. 
%--------------------------------------------------------------------------
%NOTE zatm_surface needs adjusted
zatm_surface = TT_par(strcmp(TT_par.Parameters,'zatm_surface'),7:size(TT_par,2));
zatm_hourly_on = 0;

%% Sort VPAR info
%Veg/land parameters (was POI but renamed to reduce confusion with Points
%of interest)
ksv=reshape(VEG_CODE,num_cell,1);

%Load table (needed for both options)
VPAR_T = readtable(Directories.VPAR);
vpar_list = unique(VPAR_T.Class); %Vegetation classes
No_vpar = size(vpar_list,1);  %Number of vegetation classes

%Check for C values = 1
Headers = VPAR_T.Properties.VariableNames;
Cvals = find(contains(Headers,{'Ccrowns','Cwat','Curb','Crock','Cbare'}));
Ctot = sum(VPAR_T{:,Cvals},2,'omitnan');
if any(Ctot~=1) 
    disp("Warning C values do not equal to 1");
end

% For both types
VPAR.Class = (vpar_list); %Just a list of the numbers
VPAR.Kbot = VPAR_T.Kbot;
VPAR.Krock = VPAR_T.Krock;

%Sort Crowns
Cro_n = contains(Headers,'Ccrowns');
Cro_n_num = sum(Cro_n);
IntT_cc = [VPAR_T{:,Cro_n}]; %array of values
Cro_cell = cell(No_vpar,1);
for v=1:No_vpar
    Cro_cell(v) = {IntT_cc(v,:)}; %This works
end
VPAR_T.Ccrowns = Cro_cell;

%Sort Veg_type
Veg_n = contains(Headers,'Veg_type');
Veg_n_num = sum(Veg_n);

VPAR_T = convertvars(VPAR_T,Veg_n,"cell");
inT_Vo = [VPAR_T{:,Veg_n}]; %array of values

Veg_st = strings(No_vpar,Veg_n_num);
for v=1:No_vpar
    Veg_st(v,:) = string(inT_Vo(v,:)); %This works
    VPAR_T.Veg_type{v} = Veg_st(v,:); %NOTE use of curly braces to take cell array into table
end

%Clean to remove empty data for Veg_type and Ccrowns
for v=1:No_vpar
    vt_temp = VPAR_T.Veg_type{v};
    cc_temp = VPAR_T.Ccrowns{v};
    em = strcmp(vt_temp,"");
    vt_temp(em)=[];
    cc_temp(em)=[];
    VPAR_T.Veg_type{v}=vt_temp;
    VPAR_T.Ccrowns{v}=cc_temp;
end
VPAR.Veg_type = VPAR_T.Veg_type;
VPAR.Ccrowns = VPAR_T.Ccrowns;

if OPT_Veg_Param==1
    %In this case there are single values per land cover
    %Turn into a grid
    VPAR.Ccrown = cell(m_cell,n_cell);
    VPAR.Cwat = zeros(m_cell,n_cell);
    VPAR.Curb = zeros(m_cell,n_cell);
    VPAR.Crock = zeros(m_cell,n_cell);
    VPAR.Cbare = zeros(m_cell,n_cell);
    for v=1:No_vpar
        id_land = VEG_CODE==VPAR_T.Class(v);
        VPAR.Ccrown(id_land)=VPAR_T.Ccrowns(v);
        VPAR.Cwat(id_land)=VPAR_T.Cwat(v);
        VPAR.Curb(id_land)=VPAR_T.Curb(v);
        VPAR.Crock(id_land)=VPAR_T.Crock(v);
        VPAR.Cbare(id_land)=VPAR_T.Cbare(v);
    end
elseif OPT_Veg_Param==2
    %Using grids now (which are created in pre-processing and loaded already), VPAR will be a structure
    VPAR.Ccrown = mm.CCROWN;
    VPAR.Cwat = mm.CWATER;
    if exist('mm.CURB','var') == 1
        VPAR.Curb = mm.CURB;
    else
    VPAR.Curb = mm.CWATER.*0; %As urban 0 everywhere
    end
    VPAR.Crock = mm.CROCK;
    VPAR.Cbare = mm.CBARE;
end  

% %Reshape
% VPAR.Ccrownr = reshape(VPAR.Ccrown,num_cell,1);
% VPAR.Cwatr = reshape(VPAR.Cwat,num_cell,1);
% VPAR.Curbr = reshape(VPAR.Curb,num_cell,1);
% VPAR.Crockr = reshape(VPAR.Crock,num_cell,1);
% VPAR.Cbarer = reshape(VPAR.Cbare,num_cell,1); 

%% Loop for vegetation classification

%Now take from grids directly
for k = 1:height(POI)
    row_p = POI.j(k); %Row of the point
    col_p = POI.i(k); %Column of point
    POI.VEG_CLASS(k) = VEG_CODE(row_p,col_p); %Landcover
    POI.Cwat(k) = VPAR.Cwat(row_p,col_p); % Cwat
    POI.Curb(k) = VPAR.Curb(row_p,col_p); %Curb
    POI.Crock(k) = VPAR.Crock(row_p,col_p); %Crock
    POI.Cbare(k) = VPAR.Cbare(row_p,col_p); %Cbare
    POI.Ccrown(k) = VPAR.Ccrown(row_p,col_p); %Ccrown
    idvt = VPAR.Class == POI.VEG_CLASS(k); %Find the index in the vpar table for the class, to help find the name
    POI.II(k) = VPAR.Veg_type(idvt); %Veg type name, use the veg number to find
    POI.NCrown(k) = length(POI.Ccrown(k)); %Number of crown values, in my set up always 1
    idz = matches(zatm_surface.Properties.VariableNames,POI.II{k});
    POI.zatm(k) = zatm_surface{:,idz}; %choose correct atmospheric reference height
end
POI.cc_max = repmat(max(POI.NCrown),height(POI),1);

%% SAVE PARAMS and POI TABLES FOR REFERENCE
%==========================================================================

disp('POI and veg params done')

%Save the parameter files with the model outputs
%Clean CONFIG for saving
CONFIG_s = struct2table(CONFIG_vals,AsArray=true);
CONFIG_s = rows2vars(CONFIG_s); CONFIG_s.Properties.VariableNames = {'Variable','Value'};

writetable(POI, [Directories.save '6_POI_table/POI_' IniCond.run_folder '.xlsx']);
writetable(TT_par,[Directories.save '3_Parameters/' 'TT_par.xlsx']);
writetable(OPT_PARAM,[Directories.save '3_Parameters/' 'OPT_PARAM.xlsx']);
writetable(VPAR_T,[Directories.save '3_Parameters/' 'VPAR_T.xlsx']);
writetable(CONFIG_s,[Directories.save '3_Parameters/' 'CONFIG.xlsx']);

%-----------------------------------------------------------------------
% 3. Glacier and snow parameters - in Dev_run_Point_Pro
% --------------------------------------------------------------------------
%-----------------------------------------------------------------
% 4. Carbon
%-------------------------------------------------------------------------
if exist('Ca_Data.mat','file')==2
    load('Ca_Data.mat');
elseif exist([site_name '_Ca_Data.mat'],'file')==2
    load([site_name '_Ca_Data.mat']); % TOM's FILE NAMING HAS SITE IN IT - PROVIDED BY THE PRE_PROCESSING SCRIPTS AT STEP 3
else
    disp("Ca Data file missing!")
    return
end
d1 = find(abs(Date_CO2-datenum(Date(1)))<1/36);
d2 = find(abs(Date_CO2-datenum(Date(end)))<1/36);
Ca=Ca(d1:d2);
clear d1 d2 Date_CO2 id_df
Oa = 210000;% Intercellular Partial Pressure Oxygen [umolO2/mol] -


%% LOAD AND PART A OF METEOROLOGY
%==============================================================================

%Consider sensor heights - you should add these onto the plant height in
%the zatm parameters

if OPT_Forcing == 1
    Meteo_data = load(Directories.forc_meteo,meteo_name);
    Meteo_data = Meteo_data.(meteo_name);
    Forcing_Date = Meteo_data.DateTime;
    Ta = Meteo_data.Ta; %Air temperature, degrees C
    U = Meteo_data.RH; %Relative humidity, %
    Ws = Meteo_data.WS; %Wind speed, ms-1
    Pr = Meteo_data.Pr; %Precipitation, mm 
    SWin = Meteo_data.SWin; %Incoming shortwave, Wm-2  
    SWout = Meteo_data.SWout; %Outgoing shortwave, Wm-2
    Nin = Meteo_data.LWin; %Incoming longwave, Wm-2
    LWout = Meteo_data.LWout; %Outgoing longwave, Wm-2
    
    %Lapse rates
    Meteo_Params.hm_Ta_lapse = load(ta_lapse_file); %These are the Ta lapse rates from TOPKAPI, per hour and month for main station 144, catchment 406
    Meteo_Params.hm_Ta_lapse = Meteo_Params.hm_Ta_lapse.(ta_lapse_name); %Pull out of structure. The lapse rate column should be named 'Ta_lapse'
    Meteo_Params.Ldown_lapse = -0.031; %from Marty et al. (2002) p145
    %Pr lapse - based on ratio per month
    Meteo_Params.Pr_lapse = load(pr_lapse_file);
    Meteo_Params.Pr_lapse = Meteo_Params.Pr_lapse.(pr_lapse_name); %Take out of structure, this is the fit of ratio = (p1 * elevation) + p2. Just multiply ratio by Pr. 
    %Radiation lapse rates
    Meteo_Params.SAB1_lapse = 0.0049; %Wm-2 per m (from Simone, for the Alps, may be a little high for Andes), radiation increases with elevation
    Meteo_Params.SAB2_lapse = 0.0080; %Wm-2 per m (from Simone, for the Alps)
    Meteo_Params.PARB_lapse = 0.0047; %Wm-2 per m (from Simone, for the Alps)
    %Station elevations
    Meteo_Params.St_el = CONFIG_vals.Meteo_el;
    
    %Calculate radiation partition once to get t_bef and t_aft 
    a=17.27; b=237.3;
    Uf = U/100; %Change to fraction; (this is done again later for _P var)
    esat=611.*exp(a.*Ta./(b+Ta)); %Vapour pressure at saturation (Pa)
    ea=Uf.*esat;                 %Vapour pressure (Pa)
    Ds= esat - ea;              %Vapor Pressure Deficit (Pa)
    Ds(Ds<0)=0; 
    xr=a.*Ta./(b+Ta)+log10(Uf); 
    Tdew=b.*xr./(a-xr);               %Presumed dewpoint temperature (�C)
    clear a b xr;
    
    %Run radiation partition once to get t_bef and t_aft, and the radiation for
    %distribution
    GRAPH_VAR=0;
    Forcing_Date_num =datenum(Forcing_Date);
    [SD,SB,SAD1,SAD2,SAB1,SAB2,PARB,PARD,N,Rsws,t_bef,t_aft]=Automatic_Radiation_Partition_I(Forcing_Date_num,Lat,Lon,Meteo_el,IniCond.DeltaGMT,Pr,Tdew,SWin,GRAPH_VAR);
    clear N Rsws

% =======  Set for fully distributed
elseif OPT_Forcing == 2
    t_bef = CONFIG_vals.t_bef;
    t_aft = CONFIG_vals.t_aft;
end

%Tmod parameters
OPT_Decouple = OPT_PARAM_vals.OPT_Decouple;
if OPT_Decouple == 0 || OPT_Decouple == 1 %No Tmod applied or using Cooling method
    Meteo_Params.TmodB = 0;
elseif OPT_Decouple == 2 %Simple bias correction
    Meteo_Params.TmodB = OPT_PARAM_vals.TmodB; %Tmod bias (positive reduces temperature over ice)
elseif OPT_Decouple == 3 %Uses a relationship with optional bias correction 
    Meteo_Params.TmodB = OPT_PARAM_vals.TmodB; %Tmod bias (positive reduces temperature over ice)
    Meteo_Params.TmodM = OPT_PARAM_vals.TmodM; %Tmod multiplier
end


% Solar variables (just for Lmax_day)- already cropped to Run time - maybe
% not necessary as given in param/init conditions?
%--------------------------------------------------------------------------
L_day=zeros(length(Datam),1); 
for j=2:24:length(Datam)
    [h_S,delta_S,zeta_S,T_sunrise,T_sunset,L_day(j)]= SetSunVariables(Datam(j,:),IniCond.DeltaGMT,Lon,Lat,t_bef,t_aft);
end

Lmax_day = max(L_day);
clear('h_S','delta_S','zeta_S','T_sunrise','T_sunset','L_day');

% Radiation variables for  topographical influence
%............................................................
%%% Slo_top [Fraction] %%% Aspect [rad] from N
[Slo_top,Aspect]=Slope_Aspect_indexes(mm.DTM_orig,cellsize,'mste');
Aspect(isnan(Aspect))=0;
Slo_top(Slo_top<0.001)=0.001;  %to avoid flow routing issues
Slo_top(mm.Youtlet,mm.Xoutlet)=0.05; %NOTE on maps and in scatter use (X,Y) but to index use Y (row) X (col)
%Note other variables (Asur,Ared,aTop,SN,Slo_pot,a_dis, pow_dis) given
%directly in Dev_Run_point_Pro as were in MOD_PARAM Multipoint

% Computation Horizon Angle
[HZ,Zasp] = Horizon_Angle(mm.DTM_orig,cellsize);
%%% HZ Horizon angle array [angular degree]
%%% Z Azimuth directions  [angular degree] from N

%%% Sky View Factor and Terrain Configuration Factor
[SvF,Ct] = Sky_View_Factor(mm.DTM_orig,atan(Slo_top)*180/pi,Aspect,HZ,Zasp);
ShF=zeros(m_cell,n_cell,size(Date,1),'single'); %Needs to be single for memory for long runs
for t=1:size(Date,1)
[h_S(t),delta_S(t),zeta_S(t),T_sunrise(t),T_sunset(t),L_day(t)]= SetSunVariables(Datam(t,:),IniCond.DeltaGMT,Lon,Lat,t_bef,t_aft); %These are one value per time step
[ShF(:,:,t)] = Shadow_Effect(DTM,h_S(t),zeta_S(t),HZ,Zasp); %ShF is x,y grid
end

%Collect sun variables
Sun_Vars.ShF = ShF; %grid by timestep
Sun_Vars.zeta_S = zeta_S; %timeseries
Sun_Vars.h_S = h_S; %timeseries
Sun_Vars.SvF = SvF; %single grid
Sun_Vars.Ct = Ct; %single grid
Sun_Vars.Slo_top = Slo_top; %single grid
Sun_Vars.Aspect = Aspect; %Single grid

% Crop to time
%.........................................................................

%  ===== For weather station point =========
if OPT_Forcing == 1
id_date_for_run = ismember(Forcing_Date,Date); %So this is the index of the forcing data for this month
% So for weather station point Meteo_P is the meteorology at the station
Meteo_P=array2table(Date);
Meteo_P.Properties.VariableNames = {'Date'};
%Temperature
Meteo_P.Ta = Ta(id_date_for_run); %For the hour
%Sort later.....Ta_P_day = Ta(pdind); %For the 24 hours before
%Longwave incoming
Meteo_P.N = Nin(id_date_for_run);
%Relative humidity
if max(max(U))>=1
    Meteo_P.U = U(id_date_for_run)./100; %Change to fraction
else
    Meteo_P.U = U(id_date_for_run);
end
Meteo_P.U(Meteo_P.U>1)=1; %Cannot be more than 100%
%Wind speed
Meteo_P.Ws = Ws(id_date_for_run);
Meteo_P.Ws(Meteo_P.Ws < 0.01) = 0.01; %Should not be zero, but double check
%Precipitation
Meteo_P.Pr = Pr(id_date_for_run);
%Incoming shortwave radiation
Meteo_P.SWin = SWin(id_date_for_run);
%Dew point temperature
Meteo_P.Tdew = Tdew(id_date_for_run);
%Radiation
Meteo_P.SAD1 = SAD1(id_date_for_run)'; %Note need to transpose here
Meteo_P.SAD2 = SAD2(id_date_for_run)';
Meteo_P.SAB1 = SAB1(id_date_for_run)';
Meteo_P.SAB2 = SAB2(id_date_for_run)';
Meteo_P.PARB = PARB(id_date_for_run)';
Meteo_P.PARD = PARD(id_date_for_run)';
%Air pressure will be calculated based on elevation
%Vapour pressure will be calculated per point
disp('Meteo loaded')
elseif OPT_Forcing == 2 || OPT_Forcing ==3
Meteo_P = []; %This is just to not break the function
end


%% SINGLE POINT LAUNCHER FOR PERSONAL COMPUTER
%==========================================================================

if IniCond.mode == "point"

% Time counter
%--------------------------------------------------------------------------
tic;

%Main function
%--------------------------------------------------------------------------
Dev_run_Point_Pro(Directories, IniCond, selected_point, POI, ksv, dateRun, TT_par, zatm_surface, dtm_file,t_bef,t_aft,Meteo_P,Meteo_Params,Datam,Sun_Vars,dt,dth,OPT_PARAM_vals,mm,Ca,Oa,CONFIG_vals,VPAR,OPT_Num);

% Computational time
%--------------------------------------------------------------------------
Computational_Time =toc;
disp('Computation time - Single Point')
disp([num2str(round(Computational_Time/60,1)) ' mins'])

%% Memory use - Windows only
currentFolder = pwd;
if ~contains(currentFolder,"nfs") 
[user, sys] = memory; % Windows only
disp(['Mem used in the Starter: ', num2str(user.MemUsedMATLAB/1e6), ' MB'])
end


%% MULTIPLE POINT LAUNCHER 
%==========================================================================
% Specify the desired number of workers
%==========================================================================

elseif IniCond.mode == "multipoint"

% Workers - Only for personal computer
%--------------------------------------------------------------------------

%if I am working on my personal computer define this
currentFolder = pwd;
if ~contains(currentFolder,"nfs") 

    numWorkers = 2; % Example: Set to 4 workers
    
    % Create a parallel pool with the specified number of workers
    poolobj = gcp('nocreate'); % Check if a pool already exists
    if isempty(poolobj)
        parpool(numWorkers); % Create a new pool if one doesn't exist
    elseif poolobj.NumWorkers ~= numWorkers
        % If a pool exists with a different size, delete it and create a new one
        delete(poolobj);
        parpool(numWorkers);
    end

end


% Computational time - Time counter - For personal computer or HPC
%--------------------------------------------------------------------------
tic;

% Specific tasks - Here define the runs - TO CHECK
%--------------------------------------------------------------------------

Torun = names; %["Cluster_001","Cluster_002"]; %Set names to run 

% Parallel computing launch for the Model
%--------------------------------------------------------------------------
parfor k = 1:length(Torun) %length(names)  % 3    
    try
        Dev_run_Point_Pro(Directories, IniCond, Torun{k}, POI, ksv, dateRun, TT_par, zatm_surface, dtm_file,t_bef,t_aft,Meteo_P,Meteo_Params,Datam,Sun_Vars,dt,dth,OPT_PARAM_vals,mm,Ca,Oa,CONFIG_vals,VPAR,OPT_Num);
    catch ME
        warning('Error occurred on worker %d: %s', k, ME.message);       
    end
end

% Computational time - End of processing
%--------------------------------------------------------------------------
Computational_Time =toc;
disp('Computation time - MultiPoint ')
disp([num2str(round(Computational_Time/60,1)) ' mins'])

%% Memory use - Windows only
if ~contains(currentFolder,"nfs") 
[user, sys] = memory; % Windows only
disp(['Mem used by the Starter: ', num2str(user.MemUsedMATLAB/1e6), ' MB'])
end

else %if the label is not point or multipoint, define it well
disp('The label is not right. Choose "point" or "multipoint"')
end