%Photometry analysis of data collected with Doric.
%"aDoricData_IndividualMice" reads, analyses and stores the data for
%individual Doric Recordings with Tail Lifts or any other events defind by time

%author:Maria Chernysheva
%modifications:Zacharoula Kagiampaki

%version 30.08.2023


%Organize your data such as one folder contains files from only one experiment

%To automate as much as possible let's find a structure for the data
%storage. Since the doric file names have variety of spelling/structure, it is currently
%hard to get name of the mouse, injection and day extracted from the name of the doric file.
%So let's keep the names of the recorded files as they are, but make a
%consistent order in Folders. I would propose something like that:
%Main Folder (e.g.tail lift):Indicator (e.g.
%nLightG, GRAB-NE):Mouse ID (eg. mouse008Zach): injection (e.g. none, saline, yohimbine): day
%(day1,day2). To make life even easier with the extraction lets have it all
%in the name of the very last folder where the doric file is stored.
%eg the folder with the doric recording "nLightG_saline_tail lift_mouse
%001_Zach_0000" is stored in the folder "nLightG_mouse001Zach_saline_day1"

%PS: one can avoid this structuring in 2 ways: name all your doric files in the
%indetical way, so you can extract info easily. Or you would have to put all the names manualy



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%Clean the previous matlab sesion

close all
clearvars
clc

addpath ('K:\ZACH\In vivo\nLightG2b Project\Matlab Functions') % add path with the matalb functions
%give the folder with the raw data
DataFolder = uigetdir('K:\ZACH\In vivo\Plasticity Project'); %give the folder with the raw data

cd (DataFolder); % set the folder for saving the data
list_of_files=dir ('*.doric');
filename=list_of_files.name;

%get information about the Doric file:
DoricInfo = h5info(filename);

%read data recorded from defferent channels

%create cells with datasets
%first colum: name of the channel
for Event_Number=1:size (DoricInfo.Groups.Groups.Groups,1)
    DoricData{Event_Number,1}=DoricInfo.Groups.Groups.Groups(Event_Number).Datasets.Name ;
    CurrentChannel=sprintf('%s%s%s', DoricInfo.Groups.Groups.Groups(Event_Number).Name,'/',DoricInfo.Groups.Groups.Groups(Event_Number).Datasets.Name );
    DoricData{Event_Number,2}=h5read(filename,CurrentChannel);
end


%% 

prompt = {'How do you want to save variables, e.g. mouse008Zach. Better to have a consistent way for names',...
          'Start of the Event (seconds) e.g. 600, 780 (separated by comma "," )',...
          'Baseline window (start,end). e.g. 10,5 means that we take the time window 10 to 5 seconds before the event. You will be able to change it later with the average plot ',...
          'Event Duration (seconds). E.g. 60 seconds Tail Lift',...
          'Injection time (seconds)',...
          'Passband Frequency (Filtered data looks best with "1 Hz")',...
          'Mooving average window. 10 for ok signal, 50-100 for noisy slow signal',...
          'Sensor Name (nLightG or GRAB_N_E_1_m)',...
          'Injection name, e.g. "none", "saline", "trazodone"',...
          'Should the colors of the analysed traces reflect the injection type? "1" - Yes, "0" - No. Please go ahead and change the colors as you like :)'};
          
dlgtitle = 'Input Parametrs';
dims = [2 80];

DataFolder_split=regexp(DataFolder,'\','split');%split the DataFolder path to find the name of the folder containing doric file
Name_Experiment=DataFolder_split{end};
Name_Experiment_split=regexp(Name_Experiment,'_','split');
Sensor=Name_Experiment_split{1};

if Sensor(1:4)=='GRAB'
   Sensor_4figure='GRAB_N_E_1_m';
else
   Sensor_4figure=Sensor;
end
Mouse_ID=Name_Experiment_split{2};
Injected_Drug=Name_Experiment_split{3};
% Day=Name_Experiment_split{4};


%default values
definput = {Mouse_ID,... %1
            '600, 780, 960, 1140,1320',... %2
            '10,5',...   %3
            '60',...     %4
            '300',...    %5
            '1',...      %6      
            '10',...     %7
            Sensor_4figure,...%8
            Injected_Drug,... %9
            '1'};             %10
        
opts.Interpreter = 'tex';

answer = inputdlg(prompt,dlgtitle,dims,definput,opts);


StructVar_name=answer{1};
Time2Sinc=str2num(answer{2});
TimeInterval_TrilaFit=str2num(answer{3});
TailLift_Duration=str2num(answer{4});
Time_injection=str2num(answer{5});
f_lowpass=str2num(answer{6});
Window_movmean=str2num(answer{7});
SensorName=answer{8};
Injected_Drug=answer{9};
Colors2Plot=str2num(answer{10});
%% 
%Your signals are supposed to be stored at channels:
%AI1:isosbestic - ch1
%AI2: functional -ch2
%Console time - ch10

%If different,change the channels in the next lines:

if Sensor(end)=='R'
    FunctionalSignal_demodulated_channel=4;
else
FunctionalSignal_demodulated_channel=2;
end

IsosbesticSignal_demodulated_channel=1;
ConsoleTime_channel=size(DoricData,1); %Console Time is the last channel and might different depending on the Console config used

%extract the data
FunctionalSignal_demodulated=DoricData{FunctionalSignal_demodulated_channel, 2};
IsosbesticSignal_demodulated=DoricData{IsosbesticSignal_demodulated_channel, 2};
ConsoleTime=DoricData{ConsoleTime_channel, 2};
FontSize=12;
%choose colors for individual mice:
Color_LightBlueGrey=[0.71,0.74,0.79];
Color_DarkGrey=[0.3,0.3,0.3];
Color_NiceRed=[255, 128, 128]./255;
Color_OkGreen=[0.61,0.85,0.64];
Color_PaleMagenta=[0.88,0.64,0.88];
Color_Violet=[0.82,0.66,0.91];
Color_OkYellow=[0.91,0.82,0.33];
Color_SkyBlue=[0.0,153,255]./255;
Color_Turquoise=[109,232,179]./255;
Color_Chocolate=[210,105,30]./255;
Color_PumpkinOrange=[211,84,0]./255;

if Sensor(end)=='R'
Color_FunctionalSignal=Color_PaleMagenta;
else
Color_FunctionalSignal=Color_OkGreen;
end
Color_Isosbestic=Color_Violet;
Color_TailLift=Color_LightBlueGrey;

if Colors2Plot==1
    
    switch Injected_Drug
        case 'saline'
    Color_Plot=Color_DarkGrey;
    
        case 'trazodone' 
    Color_Plot=Color_OkYellow;
    
        case 'yohimbine'  
    Color_Plot=Color_NiceRed;

       case 'desipramine'  
    Color_Plot=Color_SkyBlue;
    
        case 'guanfacine'  
    Color_Plot=Color_Turquoise;

        case 'dexmedetomidine'  
    Color_Plot=Color_Chocolate;

        case 'BMY'  
    Color_Plot=Color_PumpkinOrange;

        otherwise
    Color_Plot=Color_DarkGrey;
%         disp (['Ups. Please check spelling of the ',Injected_Drug, '. It is not recognised in the list of the used drugs. Maybe you have to add it to the script (line 151-163)'])
    end

else
   Color_Plot=Color_FunctionalSignal;
end

Legend_FunctionalSignal=['\color[rgb]{',num2str(Color_FunctionalSignal),'}Functional (465nm)'];
Legend_IsosbesticSignal=['\color[rgb]{',num2str(Color_Isosbestic),'}Isosbestic (405nm)'];
% clean the Doric signals from the Nan
ConsoleTime_Clean=ConsoleTime;
FunctionalSignal_demodulated_Clean=FunctionalSignal_demodulated;
IsosbesticSignal_demodulated_Clean=IsosbesticSignal_demodulated;


k=1;
for Event_Number=1:length(IsosbesticSignal_demodulated)
if isnan(FunctionalSignal_demodulated(Event_Number))==1||isnan(IsosbesticSignal_demodulated(Event_Number))==1
   
    NaNIndex2Delete(k)=Event_Number;
    k=k+1;
end
end
FunctionalSignal_demodulated_Clean(NaNIndex2Delete)=[];
IsosbesticSignal_demodulated_Clean(NaNIndex2Delete)=[];
ConsoleTime_Clean(NaNIndex2Delete)=[];

%% 
cd (DataFolder);
%plot the data of the whole session
NamePlot='Raw Signals 465 and 405';

figure
PlotSession_WithEvents(ConsoleTime,[{FunctionalSignal_demodulated},{IsosbesticSignal_demodulated}],[{Color_FunctionalSignal},{Color_Isosbestic}],{Legend_FunctionalSignal,Legend_IsosbesticSignal},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'a.u.')
SavePlots(NamePlot)

NamePlot='Y-shifted Raw Signals 465 and 405';
Y_Shift_Isosbestic=mean(FunctionalSignal_demodulated_Clean)-mean(IsosbesticSignal_demodulated_Clean);
figure
PlotSession_WithEvents(ConsoleTime,[{FunctionalSignal_demodulated},{IsosbesticSignal_demodulated+Y_Shift_Isosbestic}],[{Color_FunctionalSignal},{Color_Isosbestic}],{Legend_FunctionalSignal,Legend_IsosbesticSignal},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'a.u.')
SavePlots(NamePlot)
%% Motion corrected signals
%based on the whole trace fit:
cd (DataFolder);
dT_Doric_average=max(ConsoleTime)/length(FunctionalSignal_demodulated);
FpS=1/dT_Doric_average; %Frames per Second
IsosbesticSignal_demodulated_Clean_filtered=lowpass(IsosbesticSignal_demodulated_Clean,f_lowpass,FpS);
FunctionalSignal_demodulated_Clean_filtered=lowpass(FunctionalSignal_demodulated_Clean,f_lowpass,FpS);

X=IsosbesticSignal_demodulated_Clean_filtered;
Y=FunctionalSignal_demodulated_Clean_filtered;

bls = polyfit(X,Y,1);

Y_fit_all = bls(1) .* IsosbesticSignal_demodulated_Clean + bls(2);
Y_dF_all = FunctionalSignal_demodulated_Clean - Y_fit_all;

dFF=100*((FunctionalSignal_demodulated_Clean - Y_fit_all)./Y_fit_all);

NamePlot='Corrected by the whole trace';
figure
PlotSession_WithEvents(ConsoleTime_Clean,{dFF},{Color_Plot},{'Motion Corrected'},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)

NamePlot=['F465 and F405 fitted to the whole trace'];
Legend_IsosbesticSignal_fit=['\color[rgb]{',num2str(Color_Isosbestic),'}F_4_0_5 fitted'];
figure
PlotSession_WithEvents(ConsoleTime_Clean,[{FunctionalSignal_demodulated_Clean},{Y_fit_all}],[{Color_Plot},{Color_Isosbestic}],{'F_4_6_5',Legend_IsosbesticSignal_fit},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)
%% 

% %% EXP
% cd (DataFolder);
% % dT_Doric_average=max(ConsoleTime)/length(FunctionalSignal_demodulated);
% % FpS=1/dT_Doric_average; %Frames per Second
% % IsosbesticSignal_demodulated_Clean_filtered=lowpass(IsosbesticSignal_demodulated_Clean,f_lowpass,FpS);
% % FunctionalSignal_demodulated_Clean_filtered=lowpass(FunctionalSignal_demodulated_Clean,f_lowpass,FpS);
% % 
% % X=IsosbesticSignal_demodulated_Clean_filtered;
% % Y=FunctionalSignal_demodulated_Clean_filtered;
% n=4;
% x=ConsoleTime_Clean;
% 
% Index2fit(1,:)=Index_Start_Event-IndexBeforeEvent+Index_StarFitTrial;
% Index2fit(2,:)=Index_Start_Event-IndexBeforeEvent+Index_EndFitTrial;
% 
% 
% Trim=10;
% 
% Index_2fit_modified=(round(10*FpS):Index_fit_end);
% 
% for Event_Number=1:length(Time2Sinc)
% Index_2fit_modified=[Index_2fit_modified,(Index2fit(1,Event_Number):Index2fit(2,Event_Number))];
% end
% Index_2fit_modified=[Index_2fit_modified,(length(ConsoleTime_Clean)-IndexBeforeEvent+Index_StarFitTrial:length(ConsoleTime_Clean)-Trim)];
% 
% 
% 
% y_functional=movmean(FunctionalSignal_demodulated_Clean_filtered,100);
% y_isosbestic=movmean(IsosbesticSignal_demodulated_Clean_filtered,100);
% x=ConsoleTime_Clean;
% 
% 
% fit_exp1=fit(y_functional,y_isosbestic,'exp1');
% DataVector_fit_exp1=feval(fit_exp1,dT_Doric_average);
% 
% dFF_exp=100*((y_functional-DataVector_fit_exp1./y_isosbestic));
% 
% figure
% plot(fit_exp1,'g')
% hold on
% plot(dFF_exp)
% hold on
% plot(FunctionalSignal_demodulated_Clean_filtered)
% hold on
% ylabel('a.u','Color','k');
% figure
% plot (x,dFF_exp,'Color',Color_OkGreen)
% 
% 
% NamePlot='classical without events';
% figure
% PlotSession_WithEvents(ConsoleTime_Clean,[{movmean(dFF_exp,100)}],[{Color_Plot}],{'\DeltaF/F classicalnoevents'},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'\DeltaF/F (%)')

%% 
cd (DataFolder);
Time_fit_start=Time_injection-100; %start fit 50 seconds before the injection (50 is arbitrary number)
Time_fit_end=Time_injection-20;% end the fit 20 seconds before the injection (20 is arbitrary number)

[M,Index_fit_start]=min(abs(ConsoleTime_Clean-Time_fit_start));
[M,Index_fit_end]=min(abs(ConsoleTime_Clean-Time_fit_end));

X=IsosbesticSignal_demodulated_Clean_filtered(Index_fit_start:Index_fit_end);
Y=FunctionalSignal_demodulated_Clean_filtered(Index_fit_start:Index_fit_end);

bls = polyfit(X,Y,1);

Y_fit_all = bls(1) .* IsosbesticSignal_demodulated_Clean + bls(2);
Y_dF_all = FunctionalSignal_demodulated_Clean - Y_fit_all;

dFF=100*((FunctionalSignal_demodulated_Clean - Y_fit_all)./Y_fit_all);

NamePlot='Corrected by the PreInjection fit';
figure
PlotSession_WithEvents(ConsoleTime_Clean,{movmean(dFF,Window_movmean)},{Color_Plot},{'Motion Corrected'},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)

NamePlot=['F465 and F405 fitted to the PreInjection'];
Legend_IsosbesticSignal_fit=['\color[rgb]{',num2str(Color_Isosbestic),'}F_4_0_5 fitted'];
figure
PlotSession_WithEvents(ConsoleTime_Clean,[{FunctionalSignal_demodulated_Clean},{Y_fit_all}],[{Color_Plot},{Color_Isosbestic}],{'F_4_6_5',Legend_IsosbesticSignal_fit},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'\DeltaF/F (%)')

SavePlots(NamePlot)
%% Analysis of the individual Tail Lifts
%F405 is fitted to the 5seconds baseline before each individual lift
%to be on the save side lets take 10 to 5 seconds interval before the lift
%(avoiding the elevated signal before the lift upon hand "presentation")
NamePlot='Individual Tail Lifts_fit405BeforeEachStimulus';
SecondsBeforeEvent=15; % seconds before the tail lift (for the plot)
SecondsAfterEvent_End=50; %seconds after the end of the tail lift (for the plot)
SecondsAfterEvent=TailLift_Duration+SecondsAfterEvent_End;

IndexBeforeEvent=round(SecondsBeforeEvent*FpS);
IndexAfterEvent=round(SecondsAfterEvent*FpS);

Index_StarFitTrial=IndexBeforeEvent-round(TimeInterval_TrilaFit(1)*FpS);
Index_EndFitTrial=IndexBeforeEvent-round(TimeInterval_TrilaFit(2)*FpS);

dFF_Trial=[];
dFF_G_filtered_PreTrial=[];
dFF_Trial_465=[];
dFF_Trial_405=[];

for Event_Number=1:length(Time2Sinc)
    
    [M,Index_Start_Event(Event_Number)]=min(abs(ConsoleTime_Clean-Time2Sinc(Event_Number)));
    
    Vector_FunctionalSignal_Filtered_Trial=FunctionalSignal_demodulated_Clean_filtered(Index_Start_Event(Event_Number)-IndexBeforeEvent:Index_Start_Event(Event_Number)+IndexAfterEvent);
    Vector_IsosbesticSignal_Filtered_Trial=IsosbesticSignal_demodulated_Clean_filtered(Index_Start_Event(Event_Number)-IndexBeforeEvent:Index_Start_Event(Event_Number)+IndexAfterEvent);
      

    X=Vector_IsosbesticSignal_Filtered_Trial(Index_StarFitTrial:Index_EndFitTrial);
    Y=Vector_FunctionalSignal_Filtered_Trial(Index_StarFitTrial:Index_EndFitTrial);
   
    PolynomialCoefficients_G =polyfit(X,Y,1);


    Y_fit_trial_G = PolynomialCoefficients_G(1) .*Vector_IsosbesticSignal_Filtered_Trial + PolynomialCoefficients_G(2);

    Vector_FunctionalSignal_Trial_Sub=Vector_FunctionalSignal_Filtered_Trial - Y_fit_trial_G;
    
    dFF_Trial(Event_Number,:)=100*((Vector_FunctionalSignal_Trial_Sub)./Y_fit_trial_G);

 Fbase_465=mean(Vector_FunctionalSignal_Filtered_Trial(Index_StarFitTrial:Index_EndFitTrial));
 Fbase_405=mean(Vector_IsosbesticSignal_Filtered_Trial(Index_StarFitTrial:Index_EndFitTrial));
 
 dFF_Trial_465(Event_Number,:)=100*(Vector_FunctionalSignal_Filtered_Trial-Fbase_465)/Fbase_465;
 dFF_Trial_405(Event_Number,:)=100*(Vector_IsosbesticSignal_Filtered_Trial-Fbase_405)/Fbase_405;
end


dT=(SecondsBeforeEvent+SecondsAfterEvent)/size(dFF_Trial,2);
TimeTrial=-1*(SecondsBeforeEvent):dT:SecondsAfterEvent-dT;

% choose what would you like to use for input vectors and averaging later
LineWidth=1;
dFF_Input=dFF_Trial;
Color_LastTrial= [0.6941    0.9412    0.7451]; %LightGreen
Color_FirstTrial= [0.07,0.38,0.16]; %DarkGreen

PlotTrials_WithEvents(TimeTrial,dFF_Input,TailLift_Duration,Window_movmean,'dFF with the 405 fitted baseline',Sensor_4figure, Injected_Drug, Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_TailLift,Color_Plot,LineWidth,FontSize)
SavePlots(NamePlot)

dFF_Input=dFF_Trial_465;
PlotTrials_WithEvents(TimeTrial,dFF_Input,TailLift_Duration,Window_movmean,'dFF 465',Sensor_4figure, Injected_Drug, Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_TailLift,Color_Plot,LineWidth,FontSize)
SavePlots(NamePlot)

dFF_Input=dFF_Trial_405;
PlotTrials_WithEvents(TimeTrial,dFF_Input,TailLift_Duration,Window_movmean,'dFF 405',Sensor_4figure, Injected_Drug, Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_TailLift,Color_Plot,LineWidth,FontSize)
SavePlots(NamePlot)
%% Motion corrected signals
%Exclude tail lifts. Fit from classical fitting (whole session)
cd (DataFolder);

Index2fit(1,:)=Index_Start_Event-IndexBeforeEvent+Index_StarFitTrial;
Index2fit(2,:)=Index_Start_Event-IndexBeforeEvent+Index_EndFitTrial;


Trim=10;

Index_2fit_modified=(round(10*FpS):Index_fit_end);


for Event_Number=1:length(Time2Sinc)
Index_2fit_modified=[Index_2fit_modified,(Index2fit(1,Event_Number):Index2fit(2,Event_Number))];
end
Index_2fit_modified=[Index_2fit_modified,(length(ConsoleTime_Clean)-IndexBeforeEvent+Index_StarFitTrial:length(ConsoleTime_Clean)-Trim)];

X=IsosbesticSignal_demodulated_Clean_filtered(Index_2fit_modified);
Y=FunctionalSignal_demodulated_Clean_filtered(Index_2fit_modified);

bls = polyfit(X,Y,1);

Y_fit_all = bls(1) .* IsosbesticSignal_demodulated_Clean + bls(2);
Y_dF_all = FunctionalSignal_demodulated_Clean - Y_fit_all;

dFF_classicalFit_excludeLifts=100*((FunctionalSignal_demodulated_Clean - Y_fit_all)./Y_fit_all);

NamePlot='Corrected by classical fitting-Excluding Events';
figure
PlotSession_WithEvents(ConsoleTime_Clean,{movmean(dFF_classicalFit_excludeLifts,Window_movmean)},{Color_Plot},{'Motion Corrected'},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)

NamePlot=['F465 and F405 fitted-classicalFit-exclude events'];
Legend_IsosbesticSignal_fit=['\color[rgb]{',num2str(Color_Isosbestic),'}F_4_0_5 fitted'];
figure
PlotSession_WithEvents(ConsoleTime_Clean,[{FunctionalSignal_demodulated_Clean},{Y_fit_all}],[{Color_Plot},{Color_Isosbestic}],{'F_4_6_5',Legend_IsosbesticSignal_fit},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)
%% Analysis of the individual Tail Lifts: Correct by excluding the events-Fit in the classical fitting
dFF_Trial_excludingEventsfitting=[];


for Event_Number=1:length(Time2Sinc)
    
    [M,Index_Start_Event(Event_Number)]=min(abs(ConsoleTime_Clean-Time2Sinc(Event_Number)));
    
  
    
    dFF_Trial_excludingEventsfitting(Event_Number,:)=dFF_classicalFit_excludeLifts(Index_Start_Event(Event_Number)-IndexBeforeEvent:Index_Start_Event(Event_Number)+IndexAfterEvent);

 
end


dT=(SecondsBeforeEvent+SecondsAfterEvent)/size(dFF_Trial,2);
TimeTrial=-1*(SecondsBeforeEvent):dT:SecondsAfterEvent-dT;

% choose what would you like to use for input vectors and averaging later
LineWidth=1;
dFF_Input=dFF_Trial_excludingEventsfitting;
Color_LastTrial= [0.6941    0.9412    0.7451]; %LightGreen
Color_FirstTrial= [0.07,0.38,0.16]; %DarkGreen

PlotTrials_WithEvents(TimeTrial,dFF_Input,TailLift_Duration,100,'dFF ClassicalFitting-exclude events',Sensor_4figure,Injected_Drug,Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_TailLift,Color_Plot,LineWidth,FontSize)
SavePlots('Individual Tail Lifts_ClassicalFit-exclude events')

% %% Save Variables in two ways
% StructVar_name=Name_Experiment;
% %first, save variables as they are to continue working with them later
% close all
% save('variables')
% 
% 
% %second, save them in the Structure format, to be able to average later (in
% %different script)
% varList=who;
% 
% StructVar=struct;
% %use dynamic fieldnames
% 
% for index_var = 1:numel(varList)
%   
%     StructVar.(varList{index_var}) = eval(varList{index_var});
% end 
% 
% StrStr=struct;
% StrStr.(StructVar_name)=StructVar;
% 
% save (StructVar_name,'StrStr')
% clc

%% classical without events no isosbestic
x=ConsoleTime_Clean;

Index2fit(1,:)=Index_Start_Event-IndexBeforeEvent+Index_StarFitTrial;
Index2fit(2,:)=Index_Start_Event-IndexBeforeEvent+Index_EndFitTrial;


Trim=10;

Index_2fit_modified=(round(10*FpS):Index_fit_end);

for Event_Number=1:length(Time2Sinc)
Index_2fit_modified=[Index_2fit_modified,(Index2fit(1,Event_Number):Index2fit(2,Event_Number))];
end
Index_2fit_modified=[Index_2fit_modified,(length(ConsoleTime_Clean)-IndexBeforeEvent+Index_StarFitTrial:length(ConsoleTime_Clean)-Trim)];

y_functional=movmean(FunctionalSignal_demodulated_Clean_filtered,100);
y_isosbestic=movmean(IsosbesticSignal_demodulated_Clean_filtered,100);
x=ConsoleTime_Clean;

p_functional=polyfit(x(Index_2fit_modified),y_functional(Index_2fit_modified),n);
% p_isosbestic=polyfit(x(Index_2fit_modified),y_isosbestic(Index_2fit_modified),n);

y_fit_functional = polyval(p_functional,x);
% y_fit_isosbestic = polyval(p_isosbestic,x);



% dFF_functional=y_functional./y_fit_functional;
% dFF_isosbestic=y_isosbestic./y_fit_isosbestic;

% FunctionalSignal_demodulated_Clean_corrected = FunctionalSignal_demodulated_Clean ./ dFF_isosbestic;

dFF_classicalnoeventsnoisosbestic=100*((FunctionalSignal_demodulated_Clean - y_fit_functional));
% dFF_classicalnoevents_corrected=(dFF_classicalnoevents - IsosbesticSignal_demodulated_Clean_filtered);

plot(x,y_functional,'Color',Color_OkGreen)
hold on
plot(x,y_fit_functional,'k')
hold on
plot(x,y_isosbestic,'Color',Color_Isosbestic)
hold on
plot(x,y_fit_isosbestic,'k')

% dFF_normalized=100*(dFF_functional-dFF_isosbestic);
figure
plot (x,dFF_classicalnoeventsnoisosbestic,'Color',Color_OkGreen)


NamePlot='classical without events no isosbestic';
figure
PlotSession_WithEvents(ConsoleTime_Clean,[{movmean(dFF_classicalnoeventsnoisosbestic,100)}],[{Color_Plot}],{'\DeltaF/F classicalnoeventsnoisosbestic'},Color_TailLift,Time2Sinc,TailLift_Duration,Time_injection,Sensor_4figure,Mouse_ID,Injected_Drug,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)
%% %% Analysis of the individual Tail lifts:classical without events without isosbestic AVG signal
dFF_Trial_Classicalwithoutevents=[];


for Event_Number=1:length(Time2Sinc)
    
    [M,Index_Start_Event(Event_Number)]=min(abs(ConsoleTime_Clean-Time2Sinc(Event_Number)));
    
   

    
    dFF_Trial_Classicalwithoutevents(Event_Number,:)=dFF_classicalnoeventsnoisosbestic(Index_Start_Event(Event_Number)-IndexBeforeEvent:Index_Start_Event(Event_Number)+IndexAfterEvent);

 
end


dT=(SecondsBeforeEvent+SecondsAfterEvent)/size(dFF_Trial,2);
TimeTrial=-1*(SecondsBeforeEvent):dT:SecondsAfterEvent-dT;

% choose what would you like to use for input vectors and averaging later
LineWidth=1;
dFF_Input=dFF_Trial_Classicalwithoutevents;
Color_LastTrial= [0.6941    0.9412    0.7451]; %LightGreen
Color_FirstTrial= [0.07,0.38,0.16]; %DarkGreen

PlotTrials_WithEvents(TimeTrial,dFF_Input,TailLift_Duration,100,'dFF classicalnoevents noisosbestic',Sensor_4figure, Injected_Drug, Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_TailLift,Color_Plot,LineWidth,FontSize)
SavePlots('Individual Tali Lifts_classicalnoevents noisosbestic')

%% %% Analysis of the individual Tail lifts: Modified way-Normalized excluding events
dFF_Trial_Normalized=[];


for Event_Number=1:length(Time2Sinc)
    
    [M,Index_Start_Event(Event_Number)]=min(abs(ConsoleTime_Clean-Time2Sinc(Event_Number)));
    
   

    
    dFF_Trial_Normalized(Event_Number,:)=dFF_normalized(Index_Start_Event(Event_Number)-IndexBeforeEvent:Index_Start_Event(Event_Number)+IndexAfterEvent);

 
end


dT=(SecondsBeforeEvent+SecondsAfterEvent)/size(dFF_Trial,2);
TimeTrial=-1*(SecondsBeforeEvent):dT:SecondsAfterEvent-dT;

% choose what would you like to use for input vectors and averaging later
LineWidth=1;
dFF_Input=dFF_Trial_Normalized;
Color_LastTrial= [0.6941    0.9412    0.7451]; %LightGreen
Color_FirstTrial= [0.07,0.38,0.16]; %DarkGreen

PlotTrials_WithEvents(TimeTrial,dFF_Input,TailLift_Duration,100,'dFF Normalized-exclude events',Sensor_4figure, Injected_Drug, Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_TailLift,Color_Plot,LineWidth,FontSize)
SavePlots('Individual Tail Lifts_modified way')
%% %% Save Variables in two ways
StructVar_name=Name_Experiment;
%first, save variables as they are to continue working with them later
close all
save('variables')


%second, save them in the Structure format, to be able to average later (in
%different script)
varList=who;

StructVar=struct;
%use dynamic fieldnames

for index_var = 1:numel(varList)
  
    StructVar.(varList{index_var}) = eval(varList{index_var});
end 

StrStr=struct;
StrStr.(StructVar_name)=StructVar;

save (StructVar_name,'StrStr')
clc
