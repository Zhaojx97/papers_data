function casedata=datacase_multi_energy_microgrid()


casedata.T = 24;
% hear
beishu_heat = 1;
casedata.heat_u = beishu_heat*[280,261,299,383,336,299,261,242,224,187,140,130,120,93,140,111,120,168,224,242,261,270,299,383];
casedata.heat_d = beishu_heat*[168,187,196,252,214,196,168,159,149,120,93,83,74,55,74,83,65,102,149,159,168,177,196,252];
casedata.heat_exp = beishu_heat*[205,224,233,299,261,233,205,187,177,149,111,102,93,74,80,85,93,130,177,187,205,214,233,299];
%hydrogen
casedata.hydro_u = 5*[0,0,0,0,0,0,0,0,6,10,25,30,45,35,25,15,18,9,0,0,0,0,0,0];
casedata.hydro_d = 5*[0,0,0,0,0,0,0,0,4,8,14,14,24,30,20,8,8,4,0,0,0,0,0,0];
casedata.hydro_exp = 5*[0,0,0,0,0,0,0,0,5,9,20,24,36,32,22,10,12,6,0,0,0,0,0,0];
%PV
beishu_pv = 2;
% casedata.pv_u = beishu_pv*[0,0,0,0,0,0,0,2,13,22,50,63,83,141,132,100,17,4,0,0,0,0,0,0];
% casedata.pv_d = beishu_pv*[0,0,0,0,0,0,0,1,10,18,36,52,68,117,105,81,14,3,0,0,0,0,0,0];
casedata.pv_exp = beishu_pv*[0,0,0,0,0,0,0,2,12,20,46,58,76,131,124,91,16,4,0,0,0,0,0,0];
casedata.pv_u = 1.1*casedata.pv_exp;
casedata.pv_d = 0.9*casedata.pv_exp;
%WT
beishu_wind = 40;
casedata.pwind_exp  = beishu_wind*[0.709, 0.68412 ,0.6303,0.581,0.569,0.5510,0.47680,0.43780,0.462,0.46524,0.4671,0.45956,0.4567,0.4368,0.427,0.4459,0.411,0.3622,0.398,0.4811,0.5065,0.54680,0.640,0.7009];
casedata.pwind_u = 1.2*casedata.pwind_exp;
casedata.pwind_d = 0.8*casedata.pwind_exp;
% electricity load
temp_pro = 1;
casedata.load_u = temp_pro*[524,475,442,433,392,406,370,392,431,511,513,629,657,588,532,468,452,582,555,801,689,649,529,446];
casedata.load_d = temp_pro*[402,355,382,353,322,302,327,304,366,356,411,418,496,434,429,412,339,394,445,586,472,426,448,342];
casedata.load_exp = temp_pro*[469,434,408,403,380,356,350,349,415,445,481,539,558,495,478,458,428,474,535,658,604,518,519,403];
% net load
casedata.netload_exp = casedata.load_exp - casedata.pv_exp - casedata.pwind_exp;
casedata.netload_u = casedata.load_u - casedata.pv_d - casedata.pwind_d;
casedata.netload_d = casedata.load_d - casedata.pv_u - casedata.pwind_u;
% HWS
casedata.heatwater_tank_upp = 600;% kwh
casedata.heatwater_tank_low = 10;% kwh
casedata.heatwater_tank_E0 = 300;% kwh
casedata.heatwater_tank_ET = 300;% kwh
casedata.heatwater_tank_flow_upp = 300;% kw
casedata.heatwater_tank_flow_low = -300;% kw
casedata.heatwater_tank_Hloss = 0.02/24;% 
casedata.heatwater_tank_Hloss_trans = 0.02;% 
% HWS
casedata.electricitybolier_g_u = 200;
casedata.electricitybolier_eta = 0.9;
%% parameters of hydrogen
casedata.hydro_buy = 500; 
casedata.hydro_price_buy = 4.5*ones(1,24); 

% HST
casedata.hydro_upp = 500; % kg
casedata.hydro_low = 50; % kg
casedata.hydro_E0 = 250; % kg
casedata.hydro_ET = 250; % kg
casedata.hydro_flow_upp = 200; % kg
casedata.hydro_flow_low = -200; % kg
casedata.hydro_tank_Mloss = 0.01/24;
casedata.hydro_tank_Mloss_trans = 0.01;
%% parameter for electricity device
% transfer power
casedata.g_u = 600;   
casedata.g_d = -600; 
casedata.detag = 300; 
casedata.g0 = 200;
casedata.price_in_exp = 0.01*[7,7,7,7,7,7,7,7,17,17,17,17,12,12,12,12,12,17,17,17,17,17,12,12];
casedata.price_out_exp = 0.01*[7,7,7,7,7,7,7,7,17,17,17,17,12,12,12,12,12,17,17,17,17,17,12,12]*0.9;

% BES
casedata.n_c = 0.92;
casedata.n_d = 0.92;
casedata.P_cap = 60;
casedata.electricity_E_u = 150;
casedata.electricity_E_d = 15;
casedata.E0 = 75;
casedata.ET = 75;
% HFC
casedata.fuelcell_p0 = 0;
casedata.fuelcell_delta = 200/9.09;

casedata.fuelcell_m_upp = 50;
casedata.fuelcell_m_low = 0;
casedata.hydro_fuelcell_eleCOP = 17.73; 
casedata.hydro_fuelcell_thermalCOP = 13.79; 
% EL
casedata.electrolyzer_upp = 500; 
casedata.electrolyzer_low = 0; 
casedata.electrolyzer_kEL = 0.022;


casedata.c_heat_GB = 0.15;

