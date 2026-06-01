% % Script to analyze optogenetic stimulation Doric data.
%author:Zacharoula Kagiampaki
%version:22.09.2023v1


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
          'Type of synchronization: "Time" or "TTL" ',...
          'Channel to sinc with TTL. "DI--O-1" for the 1st channel. Leave empty if not applicable',...
          'Start of the Event (seconds) e.g. 600, 780 (separated by comma "," ). Leave empty if not aplicable',...
          'Baseline window (start,end). e.g. 10,5 means that we take the time window 10 to 5 seconds before the event. You will be able to change it later with the average plot ',...
          'Event Duration (seconds). E.g. 60 seconds Tail Lift',...
          'Frequency of stimulation (Hz)',...
          'Train duration (seconds)',...
          'Passband Frequency (Filtered data looks best with "1 Hz")',...
          'Mooving average window. 10 for ok signal, 50-100 for noisy slow signal',...
          'Sensor Name (nLightG or GRAB_N_E_1_m)',...
          'Frequency name, e.g. "5Hz", "10Hz", "20Hz"',...
          'TrainDuration name name, e.g. "1sec", "5sec", "10sec"',...
          'State name, e.g. "Anaesthesia" or "Awake"',...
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
Frequency=Name_Experiment_split{3};
TrainDuration=Name_Experiment_split{4};
State=Name_Experiment_split{5};
% Injected_Drug=Name_Experiment_split{3};
% Day=Name_Experiment_split{4};


%default values
definput = {Mouse_ID,... %1
            'TTL',...    %2
            'DI--O-2',...%3
            '600, 780, 960, 1140,1320',... %4
            '30,5',...   %5 %previous 10,5
            '60',...     %6
            '5',...    %7
            '1',...    %8
            '1',...      %9      
            '10',...     %10
            Sensor_4figure,...%11
            Frequency,... %12
            TrainDuration,...%13
            State,...%14
            '1'};             %15
        
opts.Interpreter = 'tex';

answer = inputdlg(prompt,dlgtitle,dims,definput,opts);


StructVar_name=answer{1};
SynchronizationMethod=answer{2};
TTL_DIO_channel=answer{3};
Time2Sinc=str2num(answer{4});
TimeInterval_TrialFit=str2num(answer{5});
Event_Duration=str2num(answer{6});
Frequency_of_stimulation=str2num(answer{7});
Train_duration=str2num(answer{8});
f_lowpass=str2num(answer{9});
Window_movmean=str2num(answer{10});
SensorName=answer{11};
Frequency=answer{12};
TrainDuration=answer{13};
StateName=str2num(answer{14});
Colors2Plot=str2num(answer{15});


%% 

%Your signals are supposed to be stored at channels:
%AI1:isosbestic - ch1
%AI2: functional -ch2
%Console time - ch10
%TTL signal: DI--O-2 - ch7

%If different,change the channels in the next lines:

if Sensor(end)=='R'
    FunctionalSignal_demodulated_channel=4;
else
FunctionalSignal_demodulated_channel=2;
end

IsosbesticSignal_demodulated_channel=1;
ConsoleTime_channel=size(DoricData,1); %Console Time is the last channel and might different depending on the Console config used
%Find TTL channel:
if SynchronizationMethod=='TTL'
% for Doric_current_channel=1:size(DoricData,1)
%     if strfind(DoricData{Doric_current_channel, 1},TTL_DIO_channel)==1
%     TTL_DoricData_channel=Doric_current_channel;
%     end
end
% TTL_signal=DoricData{TTL_DoricData_channel, 2};
TTL_signal_channel=7;
% end

%extract the data
FunctionalSignal_demodulated=DoricData{FunctionalSignal_demodulated_channel, 2};
IsosbesticSignal_demodulated=DoricData{IsosbesticSignal_demodulated_channel, 2};
ConsoleTime=DoricData{ConsoleTime_channel, 2};
TTL_signal=DoricData{TTL_signal_channel, 2};

FontSize=12;
%choose colors for individual mice:
Color_LightBlueGrey=[0.71,0.74,0.79];
Color_DarkGrey=[0.3,0.3,0.3];
Color_NiceRed=[255, 128, 128]./255;
Color_OkGreen=[0.61,0.85,0.64];
Color_PaleMagenta=[0.88,0.64,0.88];
Color_Violet=[0.82,0.66,0.91];
Color_OkYellow=[0.91,0.82,0.33];

if Sensor(end)=='R'
Color_FunctionalSignal=Color_PaleMagenta;
else
Color_FunctionalSignal=Color_OkGreen;
end
Color_Isosbestic=Color_Violet;
Color_Event=Color_LightBlueGrey;

if Colors2Plot==1
    
    switch Frequency
        case '5Hz'
    Color_Plot=Color_DarkGrey;
    
        case '10Hz'  
    Color_Plot=Color_OkYellow;
    
        case '20Hz'  
    Color_Plot=Color_NiceRed;
    
        otherwise
        disp (['Ups. Please check spelling of the ',Frequency, '. It is not recognised in the list of the used drugs. Maybe you have to add it to the script (line 151-163)'])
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
dT_Doric_average=max(ConsoleTime)/length(FunctionalSignal_demodulated);

if SynchronizationMethod=='TTL'
TTL_signal_Clean=TTL_signal;
TTL_signal_Clean(NaNIndex2Delete)=[];

Treshold=0.8; %0.8
TTL_number=1;
for k=2:1:(length(TTL_signal_Clean)-1)
    if TTL_signal_Clean(k)>Treshold&&TTL_signal_Clean(k-1)<Treshold
        index_TTL_start(TTL_number)=k;
    end
    
    if TTL_signal_Clean(k)>Treshold&&TTL_signal_Clean(k+1)<Treshold
        index_TTL_end(TTL_number)=k;
        TTL_number=TTL_number+1;
    end
end

Time2Sinc=ConsoleTime_Clean(index_TTL_start);
Event_Duration=mean(dT_Doric_average*(index_TTL_end-index_TTL_start));
Color_Event='k';
end


%% 

%plot the data of the whole session
NamePlot='Raw Signals Functional and Isosbestic';

figure
PlotSession_WithEvents_Optostim(ConsoleTime,[{FunctionalSignal_demodulated},{IsosbesticSignal_demodulated}],[{Color_FunctionalSignal},{Color_Isosbestic}],{Legend_FunctionalSignal,Legend_IsosbesticSignal},Color_Event,Time2Sinc,Event_Duration,Sensor_4figure,Mouse_ID,Frequency,TrainDuration,State,NamePlot,FontSize,'a.u.')
SavePlots(NamePlot)

NamePlot='Y-shifted Raw Signals Functional and Isosbestic';
Y_Shift_Isosbestic=mean(FunctionalSignal_demodulated_Clean)-mean(IsosbesticSignal_demodulated_Clean);
figure
PlotSession_WithEvents_Optostim(ConsoleTime,[{FunctionalSignal_demodulated},{IsosbesticSignal_demodulated+Y_Shift_Isosbestic}],[{Color_FunctionalSignal},{Color_Isosbestic}],{Legend_FunctionalSignal,Legend_IsosbesticSignal},Color_Event,Time2Sinc,Event_Duration,Sensor_4figure,Mouse_ID,Frequency,TrainDuration,State,NamePlot,FontSize,'a.u.')
SavePlots(NamePlot)

%% Motion corrected signals
%based on the whole trace fit:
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
PlotSession_WithEvents_Optostim(ConsoleTime_Clean,{dFF},{Color_Plot},{'Motion Corrected'},Color_Event,Time2Sinc,Event_Duration,Sensor_4figure,Mouse_ID,Frequency,TrainDuration,State,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)

NamePlot=['F465 and F405 fitted to the whole trace'];
Legend_IsosbesticSignal_fit=['\color[rgb]{',num2str(Color_Isosbestic),'}F_4_0_5 fitted'];
figure
PlotSession_WithEvents_Optostim(ConsoleTime_Clean,[{FunctionalSignal_demodulated_Clean},{Y_fit_all}],[{Color_Plot},{Color_Isosbestic}],{'F_4_6_5',Legend_IsosbesticSignal_fit},Color_Event,Time2Sinc,Event_Duration,Sensor_4figure,Mouse_ID,Frequency,TrainDuration,State,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)
%% Motion corrected signals
%PreFirstTTL fit
cd (DataFolder);
Time_fit_start=index_TTL_start(1)-200; %start fit 100 sec before first TTL signal ,200 for3Pulses/10minIntervals
Time_fit_end=index_TTL_start(1)-50;% end the fit 50 sec before first TTL signal 

[M,Index_fit_start]=min(abs(ConsoleTime_Clean-Time_fit_start));
[M,Index_fit_end]=min(abs(ConsoleTime_Clean-Time_fit_end));

X=IsosbesticSignal_demodulated_Clean_filtered(Index_fit_start:Index_fit_end);
Y=FunctionalSignal_demodulated_Clean_filtered(Index_fit_start:Index_fit_end);

bls = polyfit(X,Y,1);

Y_fit_all = bls(1) .* IsosbesticSignal_demodulated_Clean + bls(2);
Y_dF_all = FunctionalSignal_demodulated_Clean - Y_fit_all;

dFF=100*((FunctionalSignal_demodulated_Clean - Y_fit_all)./Y_fit_all);

NamePlot='Corrected by the PreFirstTTL fit';
figure
PlotSession_WithEvents_Optostim(ConsoleTime_Clean,{movmean(dFF,Window_movmean)},{Color_Plot},{'Motion Corrected'},Color_Event,Time2Sinc,Event_Duration,Sensor_4figure,Mouse_ID,Frequency,TrainDuration,State,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)

NamePlot=['F465 and F405 fitted to the PreFirstTTL'];
Legend_IsosbesticSignal_fit=['\color[rgb]{',num2str(Color_Isosbestic),'}F_4_0_5 fitted'];
figure
PlotSession_WithEvents_Optostim(ConsoleTime_Clean,[{FunctionalSignal_demodulated_Clean},{Y_fit_all}],[{Color_Plot},{Color_Isosbestic}],{'F_4_6_5',Legend_IsosbesticSignal_fit},Color_Event,Time2Sinc,Event_Duration,Sensor_4figure,Mouse_ID,Frequency,TrainDuration,State, NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)
%% Analysis of the individual OptoStim
%F405 is fitted to the 5seconds baseline before each stimulation
%to be on the save side lets take 10 to 5 seconds interval before the
%stimulation. This is arbitrary, it can be changed. The time interval is
%defined earlier in the prompt Baseline window>TimeInterval_TrialFit.
%Group TTL signals into stimulations (n=5 or n=3) given the train duration and the
%frequency
NamePlot='Individual TTL Stimulations_fit405BeforeEachStimulus';

SecondsBeforeEvent=100; % seconds before the stimulation (for the plot)
SecondsAfterEvent_End=150; %seconds after the end of stimulation (for the plot) %119 for 2min interval, 150 for 10min Intervals
SecondsAfterEvent=Event_Duration+SecondsAfterEvent_End;

IndexBeforeEvent=round(SecondsBeforeEvent*FpS);
IndexAfterEvent=round(SecondsAfterEvent*FpS);

Index_StarFitTrial=IndexBeforeEvent-round(TimeInterval_TrialFit(1)*FpS);
Index_EndFitTrial=IndexBeforeEvent-round(TimeInterval_TrialFit(2)*FpS);

Stimulations_start = index_TTL_start(1:end);
Stimulations_end = index_TTL_end(1:end);
Stimulations_array = [Stimulations_start; Stimulations_end];

Fr=Frequency;

if strcmp(Fr, '5Hz') 

   TD = TrainDuration;
  if strcmp(TD, '1sec') %Replace == with strcmp() for string comparison (TD comparison).

    S1 = Stimulations_array(:, 1:5);
    S2 = Stimulations_array(:, 6:10);
    S3 = Stimulations_array(:, 11:15);
%     S4 = Stimulations_array(:, 16:20);
%     S5 = Stimulations_array(:, 21:25);

    Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
    Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 15]);

elseif strcmp(TD, '5sec')

    S1 = Stimulations_array(:, 1:25); %1:2 = :
    S2 = Stimulations_array(:, 26:50);
    S3 = Stimulations_array(:, 51:75);
%     S4 = Stimulations_array(:, 76:100);
%     S5 = Stimulations_array(:, 101:125);

    Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
    Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 75]);

elseif strcmp(TD, '10sec')

    S1 = Stimulations_array(:, 1:50);
    S2 = Stimulations_array(:, 51:100);
    S3 = Stimulations_array(:, 101:150);
%     S4 = Stimulations_array(:, 151:200);
%     S5 = Stimulations_array(:, 201:250);

    Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
    Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 150]);

   end
end  

if strcmp(Fr, '20Hz') 

    TD = TrainDuration;
  if strcmp(TD, '1sec')

    S1 = Stimulations_array(:, 1:20);
    S2 = Stimulations_array(:, 21:40);
    S3 = Stimulations_array(:, 41:60);
    S4 = Stimulations_array(:, 61:80);
    S5 = Stimulations_array(:, 81:100);

    Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
    Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 100]);

elseif strcmp(TD, '5sec')

    S1 = Stimulations_array(:, 1:100);
    S2 = Stimulations_array(:, 101:200);
    S3 = Stimulations_array(:, 201:300);
    S4 = Stimulations_array(:, 301:400);
    S5 = Stimulations_array(:, 401:500);

    Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
    Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 500]);

elseif strcmp(TD, '10sec') 
TTL_index_number=TTL_number-1; 

          if TTL_index_number == 139
          S1 = Stimulations_array(:, 1:30);
          S2 = Stimulations_array(:, 31:58);
          S3 = Stimulations_array(:, 59:85);
          S4 = Stimulations_array(:, 86:112);
          S5 = Stimulations_array(:, 113:139);

          Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
          Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 139]); %139

          elseif TTL_index_number == 135
             S1 = Stimulations_array(:, 1:27);
             S2 = Stimulations_array(:, 28:54);
             S3 = Stimulations_array(:, 55:81);
             S4 = Stimulations_array(:, 82:108);
             S5 = Stimulations_array(:, 109:135);

             Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
             Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 135]);

           elseif TTL_index_number == 136
             S1 = Stimulations_array(:, 1:27);
             S2 = Stimulations_array(:, 28:55);
             S3 = Stimulations_array(:, 56:82);
             S4 = Stimulations_array(:, 83:109);
             S5 = Stimulations_array(:, 110:136);

             Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
             Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 136]);

           elseif TTL_index_number == 137
             S1 = Stimulations_array(:, 1:27);
             S2 = Stimulations_array(:, 28:56);
             S3 = Stimulations_array(:, 57:83);
             S4 = Stimulations_array(:, 84:110);
             S5 = Stimulations_array(:, 111:137);

             Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
             Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 137]);

          elseif TTL_index_number == 82 %81
             S1 = Stimulations_array(:, 1:28); %1:27
             S2 = Stimulations_array(:, 29:55); %28:54
             S3 = Stimulations_array(:, 56:82); %55:81

             Stimulations_start_time = ConsoleTime_Clean(index_TTL_start(1:end));
             Stimulations_start_time_matrix = reshape(Stimulations_start_time, [1, 82]);
           end
  
  end

end       
        
S1_time = ConsoleTime_Clean(S1);
S2_time = ConsoleTime_Clean(S2);
S3_time = ConsoleTime_Clean(S3);
% S4_time = ConsoleTime_Clean(S4);
% S5_time = ConsoleTime_Clean(S5);

S1_time_start = S1_time(1); %S1_time(1,1)=S1_time(1), it's single column array
S2_time_start = S2_time(1);
S3_time_start = S3_time(1);
% S4_time_start = S4_time(1);
% S5_time_start = S5_time(1);

% Time_stimulations_start = [S1_time_start, S2_time_start, S3_time_start, S4_time_start, S5_time_start];
Time_stimulations_start = [S1_time_start, S2_time_start, S3_time_start];

dFF_Trial=[];
dFF_G_filtered_PreTrial=[];
dFF_Trial_465=[];
dFF_Trial_405=[];

for Event_Number=1:length(Time_stimulations_start)
[M,Index_Start_Event(Event_Number)]=min(abs(ConsoleTime_Clean-Time_stimulations_start(Event_Number)));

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

PlotTrials_WithEvents_Optostim(TimeTrial,dFF_Input,Event_Duration,Window_movmean,'dFF with the 405 fitted baseline',Sensor_4figure, Frequency, TrainDuration, State, Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_Event,Color_Plot,LineWidth,FontSize)
SavePlots(NamePlot)
%% only 465-functional

dFF_Input=dFF_Trial_465;
PlotTrials_WithEvents_Optostim(TimeTrial,dFF_Input,Event_Duration,Window_movmean,'dFF 465',Sensor_4figure, Frequency, TrainDuration,State,Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_Event,Color_Plot,LineWidth,FontSize)
SavePlots('only 465')
%% only 405-isosbestic

dFF_Input=dFF_Trial_405;
PlotTrials_WithEvents_Optostim(TimeTrial,dFF_Input,Event_Duration,Window_movmean,'dFF 405',Sensor_4figure, Frequency, TrainDuration,State,Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_Event,Color_Plot,LineWidth,FontSize)
SavePlots('only 405')
%% Motion corrected signals
%Exclude TTL signals Fit from classical fitting (whole session)
cd (DataFolder);

Index2fit(1,:)=Index_Start_Event-IndexBeforeEvent+Index_StarFitTrial;
Index2fit(2,:)=Index_Start_Event-IndexBeforeEvent+Index_EndFitTrial;


Trim=10;

Index_2fit_modified=(round(10*FpS):Index_fit_end);


for Event_Number=1:length(Time_stimulations_start)
Index_2fit_modified=[Index_2fit_modified,(Index2fit(1,Event_Number):Index2fit(2,Event_Number))];
end
Index_2fit_modified=[Index_2fit_modified,(length(ConsoleTime_Clean)-IndexBeforeEvent+Index_StarFitTrial:length(ConsoleTime_Clean)-Trim)];

X=IsosbesticSignal_demodulated_Clean_filtered(Index_2fit_modified);
Y=FunctionalSignal_demodulated_Clean_filtered(Index_2fit_modified);

bls = polyfit(X,Y,1);

Y_fit_all = bls(1) .* IsosbesticSignal_demodulated_Clean + bls(2);
Y_dF_all = FunctionalSignal_demodulated_Clean - Y_fit_all;

dFF_classicalFit_excludeTTLs=100*((FunctionalSignal_demodulated_Clean - Y_fit_all)./Y_fit_all);

NamePlot='Corrected by classical fitting-Excluding Events';
figure
PlotSession_WithEvents_Optostim(ConsoleTime_Clean,{movmean(dFF_classicalFit_excludeTTLs,Window_movmean)},{Color_Plot},{'Motion Corrected'},Color_Event,Time2Sinc,Event_Duration,Sensor_4figure,Frequency,TrainDuration,State,Mouse_ID,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)

NamePlot=['F465 and F405 fitted-classicalFit-exclude events'];
Legend_IsosbesticSignal_fit=['\color[rgb]{',num2str(Color_Isosbestic),'}F_4_0_5 fitted'];
figure
PlotSession_WithEvents_Optostim(ConsoleTime_Clean,[{FunctionalSignal_demodulated_Clean},{Y_fit_all}],[{Color_Plot},{Color_Isosbestic}],{'F_4_6_5',Legend_IsosbesticSignal_fit},Color_Event,Time2Sinc,Event_Duration,Sensor_4figure,State,Mouse_ID,Frequency,TrainDuration,NamePlot,FontSize,'\DeltaF/F (%)')
SavePlots(NamePlot)

%% Analysis of the individual Opto Stimulations: Correct by excluding TTL signals Fit in the classical fitting
dFF_Trial_excludingTTLsfitting=[];


for Event_Number=1:length(Time_stimulations_start)
    
    [M,Index_Start_Event(Event_Number)]=min(abs(ConsoleTime_Clean-Time_stimulations_start(Event_Number)));
    
  
    
    dFF_Trial_excludingTTLsfitting(Event_Number,:)=dFF_classicalFit_excludeTTLs(Index_Start_Event(Event_Number)-IndexBeforeEvent:Index_Start_Event(Event_Number)+IndexAfterEvent);

 
end


dT=(SecondsBeforeEvent+SecondsAfterEvent)/size(dFF_Trial,2);
TimeTrial=-1*(SecondsBeforeEvent):dT:SecondsAfterEvent-dT;

% choose what would you like to use for input vectors and averaging later
LineWidth=1;
dFF_Input=dFF_Trial_excludingTTLsfitting;
Color_LastTrial= [0.6941    0.9412    0.7451]; %LightGreen
Color_FirstTrial= [0.07,0.38,0.16]; %DarkGreen

PlotTrials_WithEvents_Optostim(TimeTrial,dFF_Input,Event_Duration,100,'dFF ClassicalFitting-exclude events',Sensor_4figure,Frequency, TrainDuration,State,Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_Event,Color_Plot,LineWidth,FontSize)
SavePlots('Individual TTL Stimulations_ClassicalFit-exclude events')

%% Analysis of the individual OptoStim: Modified way

dFF_Trial_Normalized=[];


for Event_Number=1:length(Time_stimulations_start)
    
    [M,Index_Start_Event(Event_Number)]=min(abs(ConsoleTime_Clean-Time_stimulations_start(Event_Number)));
    
  
    
    dFF_Trial_Normalized(Event_Number,:)=dFF_normalized(Index_Start_Event(Event_Number)-IndexBeforeEvent:Index_Start_Event(Event_Number)+IndexAfterEvent);

 
end


dT=(SecondsBeforeEvent+SecondsAfterEvent)/size(dFF_Trial,2);
TimeTrial=-1*(SecondsBeforeEvent):dT:SecondsAfterEvent-dT;

% choose what would you like to use for input vectors and averaging later
LineWidth=1;
dFF_Input=dFF_Trial_Normalized;
Color_LastTrial= [0.6941    0.9412    0.7451]; %LightGreen
Color_FirstTrial= [0.07,0.38,0.16]; %DarkGreen

PlotTrials_WithEvents_Optostim(TimeTrial,dFF_Input,Event_Duration,100,'dFF Normalized-events excluded',Sensor_4figure, Frequency, TrainDuration, State,Mouse_ID, Color_FirstTrial,Color_LastTrial,Color_Event,Color_Plot,LineWidth,FontSize)
SavePlots('Individual TTL Stimulations_normalized-modified way')
%% Save Variables in two ways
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