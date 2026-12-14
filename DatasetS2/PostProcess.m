clear
clc
close all


%% load datasets

addpath('ExperimentalData')

allFiles = dir('**');

Ngood = 0;
for fileIDX = 1:size(allFiles,1)
    if contains(allFiles(fileIDX,1).name, '.mat')
        Ngood = Ngood+1;
        matlabFiles(Ngood,1) = allFiles(fileIDX,1);
    end
end

for fileIDX = 1:size(matlabFiles,1)
    rawDataSet{fileIDX} = load([matlabFiles(fileIDX,1).folder,'\',matlabFiles(fileIDX,1).name]);
    t_u{fileIDX} = rawDataSet{fileIDX}.moku.data(:,1);
    V_F_u{fileIDX} = rawDataSet{fileIDX}.moku.data(:,2);
    V_v_u{fileIDX} = rawDataSet{fileIDX}.moku.data(:,3);
end

forceSettings = xlsread('0_AmplifierSettings.xlsx');
w = forceSettings(:,2);





%% raw data

fileMax = 94;



for fileIDX = 1:fileMax
    if fileIDX == fileMax
        % figure
        % plot(t{fileIDX},V_F{fileIDX})
        % figure
        % plot(t{fileIDX},V_v{fileIDX})
    end
end

%% match raw data to force settings

foundSuccess = cell(size(forceSettings,1),1);

for rowIDX = 1:size(forceSettings,1)
    freqIdentifier = ['w',num2str(forceSettings(rowIDX,2)),'_'];
    gainIdentifier = ['g',num2str(forceSettings(rowIDX,4)),'_'];
    vibrometerGainIdentifier = ['vG20'];
    geometryIdentifier = ['GoodGeo9'];
    foundSuccess{rowIDX,1} = [];
    for fileIDX = 1:size(matlabFiles,1)
        if contains(matlabFiles(fileIDX,1).name,freqIdentifier) && contains(matlabFiles(fileIDX,1).name,gainIdentifier)
            if contains(matlabFiles(fileIDX,1).name,vibrometerGainIdentifier) && contains(matlabFiles(fileIDX,1).name,geometryIdentifier)
                foundSuccess{rowIDX,1} = [foundSuccess{rowIDX,1}; fileIDX];
            end
        end
    end
end


for rowIDX = 1:size(forceSettings,1)
    if isempty(foundSuccess{rowIDX,1})
        disp(['Found no time series for w',(num2str(forceSettings(rowIDX,2))),' and g',num2str(forceSettings(rowIDX,4))])
        t_r{rowIDX} = [];
        V_F_r{rowIDX} = [];
        V_v_r{rowIDX} = [];
    elseif size(foundSuccess{rowIDX,1},1) == 1
        t_r{rowIDX} = t_u{foundSuccess{rowIDX,1}};
        V_F_r{rowIDX} = V_F_u{foundSuccess{rowIDX,1}};
        V_v_r{rowIDX} = V_v_u{foundSuccess{rowIDX,1}};
    elseif size(foundSuccess{rowIDX,1},1) > 1
        t_r{rowIDX} = t_u{max(foundSuccess{rowIDX,1})};
        V_F_r{rowIDX} = V_F_u{max(foundSuccess{rowIDX,1})};
        V_v_r{rowIDX} = V_v_u{max(foundSuccess{rowIDX,1})};
    end
end







%% remove unforced region



rowPLOT = 13;

% figure
% plot(t_r{rowPLOT},V_F_r{rowPLOT})
% figure
% plot(t_r{rowPLOT},V_v_r{rowPLOT},'-b','LineWidth',2.5)
% xlabel('t (s)')
% ylabel('V (V)')
% grid on
% box on
% set(gca,'LineWidth',2.5)
% set(gca,'FontSize',18)
% title('Geometry 9, Full Measurement Window')

% obtained by observing each time series independently
shakerStart = xlsread('1_ShakerTurnsOn.xlsx');

for rowIDX = 1:size(forceSettings,1)
    if ~isempty(t_r{rowIDX})
        t_s{rowIDX} = t_r{rowIDX}(t_r{rowIDX} > shakerStart(rowIDX));
        t_z{rowIDX} = t_r{rowIDX}(t_r{rowIDX} < shakerStart(rowIDX));
        [~, shakerStartIDX] = max(t_r{rowIDX} == t_s{rowIDX}(1));
        V_F_s{rowIDX} = V_F_r{rowIDX}(shakerStartIDX:end);
        V_F_z{rowIDX} = V_F_r{rowIDX}(1:(shakerStartIDX-1));
        V_v_s{rowIDX} = V_v_r{rowIDX}(shakerStartIDX:end);
        V_v_z{rowIDX} = V_v_r{rowIDX}(1:(shakerStartIDX-1));
    end
end


%% convert from voltage into reading

% vibrometer gain
vG = 20; % m/(s*V)

% moku gain
mG = 10; % -20 dB correction

% load sensor gain
FG = 21.03e-3; % V/N


for rowIDX = 1:size(forceSettings,1)
    F_s{rowIDX} = V_F_s{rowIDX} / FG;
    v_s{rowIDX} = V_v_s{rowIDX} * vG * mG;
    v_s{rowIDX} = V_v_s{rowIDX} * vG * mG;
    v_z{rowIDX} = V_v_z{rowIDX} * vG * mG;
    v_r{rowIDX} = V_v_r{rowIDX} * vG * mG;
    %vmax(rowIDX) = max(abs(v_s{rowIDX}));
end









%% compute sensor zero

vAmp_zero = zeros(size(forceSettings,1),1);

for rowIDX = 1:size(forceSettings,1)
    vAmp_zero(rowIDX) = sqrt( mean( ( v_z{rowIDX} - mean(v_z{rowIDX}) ) .^ 2 ) ) * sqrt(2);
end


%% 


rowPLOT = 12;

figure
plot(t_s{rowPLOT},v_s{rowPLOT},'-b','LineWidth',2.5)
xlabel('Time (s)')
ylabel('Velocity (mm/s)')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',18)
title(['Unfiltered, w_{F}=',num2str(w(rowPLOT)),' P/P_{cr}=',num2str(forceSettings(rowPLOT,1))])


figure
plot(t_s{rowPLOT},smoothdata(v_s{rowPLOT},"rlowess",7),'-r','LineWidth',2.5)
%xlabel('Time (s)')
%ylabel('Panel Velocity (mm/s)')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',40)
%title(['Robust Lowess Filter, w_{F}=',num2str(w(rowPLOT)),' P/P_{cr}=',num2str(forceSettings(rowPLOT,1))])
axis([4 4.02 -75 75])

figure
plot(t_s{rowPLOT},F_s{rowPLOT},'-b','LineWidth',2.5)
xlabel('Time (s)')
ylabel('Force (N)')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',18)

%% compute amplitude


CapCutoff = [4 5 52 53 58 59];
CutoffEnds = [5 5 5 5 5 5];
MostlyCutoff = [];
FullCutoff = [1 2 3 47 48 49 50 51 56 57];
Noisy = [1:1:92];
rlowess_window = ones(92,1)*5;


tDefinitelySteady = 5;

vAmp_ss = zeros(size(forceSettings,1),1);

for rowIDX = 1:size(forceSettings,1)
    normal = 1;

    if any(rowIDX == CapCutoff)
        normal = 0;
        tStart = CutoffEnds(rowIDX == CapCutoff);
        [~,cutoffIDX] = max((abs(t_s{rowIDX}-tStart)<1e-6));
        v_s_cutoff = v_s{rowIDX}(cutoffIDX:end);
        vAmp_ss(rowIDX) = sqrt(mean(( v_s_cutoff - mean(v_s_cutoff) ).^2)) * sqrt(2);
        t_ss{rowIDX} = t_s{rowIDX}(cutoffIDX:end);
        v_ss{rowIDX} = v_s{rowIDX}(cutoffIDX:end);
    end
    if any(rowIDX == MostlyCutoff)
        normal = 0;
        vAmp_ss(rowIDX) = max(abs(v_s{rowIDX}));
        t_ss{rowIDX} = t_s{rowIDX};
        v_ss{rowIDX} = zeros(size(t_ss{rowIDX}));
    end
    if any(rowIDX==FullCutoff)
        normal = 0;
        vAmp_ss(rowIDX) = max(abs(v_s{rowIDX}));
        t_ss{rowIDX} = t_s{rowIDX};
        v_ss{rowIDX} = zeros(size(t_ss{rowIDX}));
    end
    if any(rowIDX == Noisy)
        normal = 0;
        [~,startIDX] = max((abs(t_s{rowIDX}-tDefinitelySteady)<1e-6));
        v_s_noisetrunc = v_s{rowIDX}(startIDX:end);
        filterWindow = rlowess_window(rowIDX == Noisy);
        v_s_smoothed = smoothdata(v_s_noisetrunc,"rlowess",filterWindow);
        vAmp_ss(rowIDX) = sqrt(mean(( v_s_smoothed - mean(v_s_smoothed) ).^2)) * sqrt(2);
        t_ss{rowIDX} = t_s{rowIDX}(startIDX:end);
        v_ss{rowIDX} = v_s{rowIDX}(startIDX:end);
    end

    if normal == 1
        [~,startIDX] = max((abs(t_s{rowIDX}-tDefinitelySteady)<1e-6));
        v_s_normal = v_s{rowIDX}(startIDX:end);
        vAmp_ss(rowIDX) = sqrt(mean(( v_s_normal - mean(v_s_normal) ).^2)) * sqrt(2);
        t_ss{rowIDX} = t_s{rowIDX}(startIDX:end);
        v_ss{rowIDX} = v_s{rowIDX}(startIDX:end);
    end


    [~,startIDX] = max((abs(t_s{rowIDX}-tDefinitelySteady)<1e-6));
    F_s_normal = F_s{rowIDX}(startIDX:end);
    FAmp_SS(rowIDX) = sqrt(mean(( F_s_normal - mean(F_s_normal) ).^2)) * sqrt(2);
end




%% fourier analysis at steady state



for rowIDX = 1:size(forceSettings,1)
    Fs = 1/(max(t_r{rowIDX}/length(t_r{rowIDX})));
    L = length(v_s{rowIDX});
    fft_ss{rowIDX} = abs(fftshift(fft(v_s{rowIDX})))/max(abs(fftshift(fft(v_s{rowIDX}))));
    f_ss{rowIDX} = Fs/L*(-L/2:L/2-1);
end

rowPLOT = 28;
figure
plot(f_ss{rowPLOT},fft_ss{rowPLOT},'-b','LineWidth',2.5)
axis([0 4000 0 1])
xlabel('Frequency (Hz)')
ylabel('|Fourier Transform|')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',18)
title(['w_{F}=',num2str(w(rowPLOT)),' P/P_{cr}=',num2str(forceSettings(rowPLOT,1))])


%% fourier bifurcation

relevantFraction = 0.1;

for rowIDX = 1:size(forceSettings,1)
    AmplitudeSpace = fft_ss{rowIDX};
    FrequencySpace = f_ss{rowIDX};
    [~,localPeakStorage] = findpeaks(AmplitudeSpace);
    % localPeakIDX = zeros(length(AmplitudeSpace),1);
    % localPeakIDX(localPeakStorage) = 1;
    localPeakIDX = ones(length(AmplitudeSpace),1);
    relevantAmpIDX = (AmplitudeSpace > relevantFraction);
    bifurcationIDX = ( localPeakIDX .* relevantAmpIDX ) == 1;
    bifurcationFourier{rowIDX} = FrequencySpace(bifurcationIDX);
end


figure
hold on
for rowIDX = 1:46
    plot(ones(length(bifurcationFourier{rowIDX}),1)*w(rowIDX), bifurcationFourier{rowIDX},'.','MarkerSize',20,'Color',[0.7 0 1])
end
axis([250 2500 0 8000])
%xlabel('Frequency (Hz)')
%ylabel(['Relevant Modes (',num2str(100*relevantFraction),'% threshold)'])
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',40)
%title('Force Amplitude: 0.3*P_{cr}')

figure
hold on
for rowIDX = 47:92
    plot(ones(length(bifurcationFourier{rowIDX}),1)*w(rowIDX), bifurcationFourier{rowIDX},'.','MarkerSize',20,'Color',[0.7 0 1])
end
axis([250 2500 0 8000])
%xlabel('Frequency (Hz)')
%ylabel(['Relevant Modes (',num2str(100*relevantFraction),'% threshold)'])
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',40)
%title('Force Amplitude: 0.5*P_{cr}')


%% wavelet damping estimation

rowPLOT = 83;


Fs = 1/(max(t_r{rowPLOT}/length(t_r{rowPLOT})));
[wavelet,freqWavelet] = cwt(v_s{rowPLOT},'morse',Fs);
wavelet = abs(wavelet);
wavelet = (wavelet/max(max(wavelet)));
expCurve = wavelet(abs(freqWavelet-w(rowPLOT))<30,:);
M = ( max(expCurve) - expCurve(abs(t_s{rowPLOT}-9)<1e-5)) / expCurve(abs(t_s{rowPLOT}-9)<1e-5)
zeta = abs( log( M ) ) / sqrt( pi^2 + ( log( M ) )^2 )


figure
plot(t_s{rowPLOT},wavelet(abs(freqWavelet-w(rowPLOT))<30,:),'-b','LineWidth',2.5)
xlabel('Time (s)')
ylabel(['Wavelet Amplitude at ',num2str(w(rowPLOT)),' Hz'])
grid on
box on
axis([3.2 4 0 1])
set(gca,'LineWidth',2.5)
set(gca,'FontSize',18)
title(['Wavelet Section, w_{F}=',num2str(w(rowPLOT)),' P/P_{cr}=',num2str(forceSettings(rowPLOT,1))])


%% wavelet transform

rowPLOT = 12;
ss_start = 0.8;
ss_end = 0.95;
PhaseLength = length(v_s{rowPLOT});

Fs = 1/(max(t_r{rowPLOT}/length(t_r{rowPLOT})));
[wavelet,freqVavelet] = cwt(v_s{rowPLOT},'morse',Fs);
wavelet = abs(wavelet);
wavelet = (wavelet/max(max(wavelet)));

figure
pcolor(t_s{rowPLOT}(floor(ss_start*PhaseLength):floor(ss_end*PhaseLength)),freqVavelet, wavelet(:,floor(ss_start*PhaseLength):floor(ss_end*PhaseLength)),'EdgeColor','none');
axis([9 9.2 0 4000])
xlabel('Time (s)')
ylabel('Frequency (hz)')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',18)
colorbar
set(gca,'Colormap',jet)
title(['Morse Wavelet Transform, w_{F}=',num2str(w(rowPLOT)),' P/P_{cr}=',num2str(forceSettings(rowPLOT,1))])



%% log wavelet transform

rowPLOT = 12;
ss_start = 0.1;
ss_end = 0.3;
PhaseLength = length(v_s{rowPLOT});

Fs = 1/(max(t_r{rowPLOT}/length(t_r{rowPLOT})));
[wavelet,freqVavelet] = cwt(v_s{rowPLOT},'morse',Fs);
wavelet = abs(wavelet);
wavelet = log10(wavelet/max(max(wavelet)));

figure
pcolor(t_s{rowPLOT}(floor(ss_start*PhaseLength):floor(ss_end*PhaseLength)),freqVavelet, wavelet(:,floor(ss_start*PhaseLength):floor(ss_end*PhaseLength)),'EdgeColor','none');
axis([4 4.5 0 4000])
% xlabel('Time (s)')
% ylabel('Frequency (hz)')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',40)
colorbar
set(gca,'Colormap',jet)
% title(['Log Morse Wavelet Transform, w_{F}=',num2str(w(rowPLOT)),' P/P_{cr}=',num2str(forceSettings(rowPLOT,1))])






%% numerical integration to get displacement

z_s = cell(size(forceSettings,1),1);

for rowIDX = 1:size(forceSettings,1)
    if ~any(rowIDX == CapCutoff)
        if ~any(rowIDX == MostlyCutoff)
            if ~any(rowIDX==FullCutoff)

                    filterWindow = rlowess_window(rowIDX == Noisy);
                    v_temp = smoothdata(v_s{rowIDX}-mean(v_s{rowIDX}),"rlowess",filterWindow);
                    Fs = 1/(max(t_r{rowIDX}/length(t_r{rowIDX})));
                    v_temp = highpass(v_temp,70,Fs);

                t_temp = t_s{rowIDX};
                z_s{rowIDX} = 0.9567 + cumtrapz(t_temp,v_temp);
            end
        end
    end
end

rowPLOT = 27;

figure
if ~isempty(z_s{rowPLOT})
    plot(t_s{rowPLOT},z_s{rowPLOT})
end



%%

rowPLOT = 27;


figure
plot(t_s{rowPLOT},smoothdata(v_s{rowPLOT},'rlowess',11),'-b','LineWidth',2.5)
xlabel('t (s)')
ylabel('Velocity (mm/s)')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',30)
title('Transducer Unit Conversion')
axis([3.2 10 -3 4])

%% Lyapunov exponent and correlation

for rowIDX = 1:size(forceSettings,1)
    cutData = v_ss{rowIDX}(end-50000:end);
    [~,lag, dim] = phaseSpaceReconstruction(cutData,[]);
    lyapExp(rowIDX) = lyapunovExponent(cutData,Fs,lag,dim);
    rowIDX
end

%%
for rowIDX = 1:size(forceSettings,1)
    cutData = v_ss{rowIDX}(end-5000:end);
    [~,lag, dim] = phaseSpaceReconstruction(cutData,[]);
    CoddRim(rowIDX) = correlationDimension(cutData,lag,dim);
    rowIDX
end

% 
% figure
% plot(w(1:46),lyapExp(1:46)/1000,'-b','LineWidth',2.5)
% set(gca,'FontSize',30)
% set(gca,'LineWidth',2.5)
% box on
% grid on
% axis([250 2500 -9 2.5])
% 
% figure
% plot(w(47:92),lyapExp(47:92)/1000,'-b','LineWidth',2.5)
% set(gca,'FontSize',30)
% set(gca,'LineWidth',2.5)
% box on
% grid on
% axis([250 2500 -9 2.5])
% 
% figure
% plot(w(1:46),CoddRim(1:46),'-b','LineWidth',2.5)
% set(gca,'FontSize',30)
% set(gca,'LineWidth',2.5)
% box on
% grid on
% axis([250 2500 0 5])
% 
% figure
% plot(w(47:92),CoddRim(47:92),'-b','LineWidth',2.5)
% set(gca,'FontSize',30)
% set(gca,'LineWidth',2.5)
% box on
% grid on
% axis([250 2500 0 5])

%%

% rowPLOT = 2;
% cutData = v_ss{rowPLOT}(end-50000:end);
% [~,lag, dim] = phaseSpaceReconstruction(cutData,[]);
% for dimIDX = 4:16
%     dimIDX
%     CorrConv(dimIDX) = correlationDimension(cutData,lag,dimIDX);
% end
% 
% figure
% plot(CorrConv)


%% zero-one test

for rowIDX = 1:1
    kmedian(rowIDX)=z1test(v_ss{1}(end-5000:end));
end

% figure
% plot(w(1:46),kmedian(1:46),'-b','LineWidth',2.5)
% set(gca,'FontSize',30)
% set(gca,'LineWidth',2.5)
% box on
% grid on
% axis([250 2500 0.99 1])
% 
% figure
% plot(w(47:92),kmedian(47:92),'-b','LineWidth',2.5)
% set(gca,'FontSize',30)
% set(gca,'LineWidth',2.5)
% box on
% grid on
% axis([250 2500 0.99 1])

%% phase portrait

rowPLOT = 27;
ss_frac = 0.9;

figure
if ~isempty(z_s{rowPLOT})
    PhaseLength = length(v_s{rowPLOT});
    z_x = z_s{rowPLOT}(floor(ss_frac*PhaseLength):end);
    v_y = v_s{rowPLOT}(floor(ss_frac*PhaseLength):end);
    plot(z_x*1000,v_y,'.b')
end
xlabel('Displacement (mm)')
ylabel('Velocity (mm/s)')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',30)
title(['Steady-State Phase Portrait'])
%axis([-0.2 0.0 -500 500])




%% Stroboscopic poincare map

rowPLOT = 33+46;
ss_frac = 0.7;

figure
hold on
if ~isempty(z_s{rowPLOT})
    PhaseLength = length(v_s{rowPLOT});
    z_x = z_s{rowPLOT}(floor(ss_frac*PhaseLength):end);
    v_y = v_s{rowPLOT}(floor(ss_frac*PhaseLength):end);
    plot(z_x*1000,v_y,'.b')
end
if ~isempty(z_s{rowPLOT})
    PhaseLength = length(v_s{rowPLOT});
    [~,stroboscopicIndices] = findpeaks(F_s{rowPLOT}(floor(ss_frac*PhaseLength):end));
    z_x = z_s{rowPLOT}(stroboscopicIndices);
    v_y = v_s{rowPLOT}(stroboscopicIndices);
    plot(z_x(1:round(50000/w(rowPLOT)):end)*1000,v_y(1:round(50000/w(rowPLOT)):end),'.r')
end
% xlabel('Displacement (mm)')
% ylabel('Velocity (mm/s)')
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',30)
title(['Steady-State Phase Portrait'])
legend('Phase Portrait','Stroboscopic Poincare Map')
%axis([-0.2 0.0 -500 500])




%% zero acceleration poincare map


figure
hold on
for rowIDX = 1:46
    [VelocityPeaks{rowIDX},velPeakIDX] = findpeaks(v_ss{rowIDX});
    TimePeaks{rowIDX} = t_ss{rowIDX}(velPeakIDX);
    plot(w(rowIDX)*ones(length(VelocityPeaks{rowIDX}),1),VelocityPeaks{rowIDX},'.b')
end
xlabel('Frequency (Hz)')
ylabel(['Peak Velocity (mm/s)'])
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',18)
set(gca,'YScale','log')
title('Force Amplitude: 0.3*P_{cr}')


figure
hold on
for rowIDX = 47:92
    [VelocityPeaks{rowIDX},velPeakIDX] = findpeaks(v_ss{rowIDX});
    TimePeaks{rowIDX} = t_ss{rowIDX}(velPeakIDX);
    plot(w(rowIDX)*ones(length(VelocityPeaks{rowIDX}),1),VelocityPeaks{rowIDX},'.b')
end
xlabel('Frequency (Hz)')
ylabel(['Peak Velocity (mm/s)'])
grid on
box on
set(gca,'LineWidth',2.5)
set(gca,'FontSize',18)
set(gca,'YScale','log')
title('Force Amplitude: 0.5*P_{cr}')


%% plot amplitude

plotAmplitude = 1;

if plotAmplitude

    figure
    hold on
    w_errorbar = [w(1:46); flip(w(1:46))];
    amp_errorbar = max([[vAmp_ss(1:46)-vAmp_zero(1:46); flip(vAmp_ss(1:46)+vAmp_zero(1:46))], ones(92,1)*1e-4],[],2);
    patch(w_errorbar, amp_errorbar, 'k', 'FaceAlpha',0.5, 'EdgeColor','none')
    plot(w(1:46),vAmp_ss(1:46),'-k','LineWidth',2.5)
    for rowIDX = 1:46
        plot(w(rowIDX),vAmp_ss(rowIDX),'*g','LineWidth',2.5,'MarkerSize',8)
        if any(rowIDX == CapCutoff)
            plot(w(rowIDX),vAmp_ss(rowIDX),'*y','LineWidth',2.5,'MarkerSize',8)
        end
        if any(rowIDX == MostlyCutoff)
            plot(w(rowIDX),vAmp_ss(rowIDX),'*r','LineWidth',2.5,'MarkerSize',8)
        end
        if any(rowIDX == FullCutoff)
            plot(w(rowIDX),vAmp_ss(rowIDX),'*r','LineWidth',2.5,'MarkerSize',8)
        end
        if any(rowIDX == Noisy)
            plot(w(rowIDX),vAmp_ss(rowIDX),'*b','LineWidth',2.5,'MarkerSize',8)
        end
    end
    xlabel('Force Frequency (Hz)')
    ylabel('Steady-State Velocity Amplitude (mm/s)')
    title('Force Amplitude: 0.3*P_{cr}, Vibrometer Gain: 20 m/s/V')
    set(gca,'YScale','log')
    set(gca,'LineWidth',2.5)
    set(gca,'FontSize',18)
    box on
    grid on
    axis([250 2500 5e-2 2e3])



    figure
    hold on
    w_errorbar = [w(47:92); flip(w(47:92))];
    amp_errorbar = max([[vAmp_ss(47:92)-vAmp_zero(47:92); flip(vAmp_ss(47:92)+vAmp_zero(47:92))], ones(92,1)*1e-4],[],2);
    patch(w_errorbar, amp_errorbar, 'k', 'FaceAlpha',0.5, 'EdgeColor','none')
    plot(w(47:92),vAmp_ss(47:92),'-k','LineWidth',2.5)
    for rowIDX = 47:92
        plot(w(rowIDX),vAmp_ss(rowIDX),'*g','LineWidth',2.5,'MarkerSize',8)
        if any(rowIDX == CapCutoff)
            plot(w(rowIDX),vAmp_ss(rowIDX),'*y','LineWidth',2.5,'MarkerSize',8)
        end
        if any(rowIDX == MostlyCutoff)
            plot(w(rowIDX),vAmp_ss(rowIDX),'*r','LineWidth',2.5,'MarkerSize',8)
        end
        if any(rowIDX == FullCutoff)
            plot(w(rowIDX),vAmp_ss(rowIDX),'*r','LineWidth',2.5,'MarkerSize',8)
        end
        if any(rowIDX == Noisy)
            plot(w(rowIDX),vAmp_ss(rowIDX),'*b','LineWidth',2.5,'MarkerSize',8)
        end
    end
    xlabel('Force Frequency (Hz)')
    ylabel('Steady-State Velocity Amplitude (mm/s)')
    title('Force Amplitude: 0.5*P_{cr}, Vibrometer Gain: 20 m/s/V')
    set(gca,'YScale','log')
    set(gca,'LineWidth',2.5)
    set(gca,'FontSize',18)
    box on
    grid on
    axis([250 2500 5e-2 2e3])

end




%% export

GoodGeometry9.vAmp_ss = vAmp_ss;
GoodGeometry9.vAmp_zero = vAmp_zero;
GoodGeometry9.w = w;
GoodGeometry9.CapCutoff = CapCutoff;
GoodGeometry9.CutoffEnds = CutoffEnds;
GoodGeometry9.MostlyCutoff = MostlyCutoff;
GoodGeometry9.FullCutoff = FullCutoff;
GoodGeometry9.Noisy = Noisy;
GoodGeometry9.rlowess_window = rlowess_window;
GoodGeometry9.lyapExp = lyapExp;

%save('GoodGeometry9.mat','GoodGeometry9')

%%

for wIDX = 1:46
    W(wIDX) = w(wIDX);
    V_s{wIDX} = v_s{wIDX};
    V_ss{wIDX} = v_ss{wIDX};
end