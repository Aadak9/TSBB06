%% Exercise F, final task: compression with SNR >= 30 dB
% Compare different wavelet transforms and bit allocations.
% Each setting is tested on 1000 random signals.
% The goal is to keep SNR >= 30 dB while using about 2 bits/sample.

clear; close all; clc;

% Fix the random seed so that running the script again gives the same
% sequence of random signals. The signals within that sequence differ.
rng(10);

% Treat the signal as periodic: its end connects back to its beginning.
% This also makes each DWT level produce exactly half as many
% approximation coefficients and half as many detail coefficients.
dwtmode('per','nodisp');

%% Settings to compare
% Each position in these collections describes one complete setting.
%
% For example, setting 3 uses:
%   wavelet: db8
%   decomposition levels: 7
%   bits: [8 3 5 5 4 4 2 1]

wavelets = {'db3', 'db8', 'db8', 'db8'};
levels = [3, 7, 7, 7];

% A cell array allows bit vectors of different lengths.
% N decomposition levels produce N+1 channels.
%
% The coefficient order is:
%   [aN, dN, d(N-1), ..., d1]
%
% For N=7, this means:
%   [a7, d7, d6, d5, d4, d3, d2, d1]
%
% More bits give finer quantisation and usually less reconstruction error.
% The fine-detail channels contain many coefficients, so assigning fewer
% bits to those channels can save substantial storage.
bitSettings = {
    [6;6;6;6]                 % Reference: 6 bits/sample
    [5;1;3;3;4;4;2;1]         % 1.9375 bits/sample
    [8;3;5;5;4;4;2;1]         % 2.0703 bits/sample
    [8;3;5;5;5;4;2;1]         % 2.1328 bits/sample
};

numTrials = 1000;              % Number of random signals to test
l = 256;                      % Number of samples in each signal

% Angular frequencies corresponding to the centred Fourier transform.
% They run from -pi up to, but not including, pi.
u = (-l/2:l/2-1)*2*pi/l;

numSettings = numel(levels);   % Four settings in this example

% Allocate storage for the results.
% Rows represent random signals; columns represent settings.
SNRvalues = zeros(numTrials,numSettings);
bpsValues = zeros(numTrials,numSettings);

%% Generate random signals using the lab guide's procedure
% Generate the signals once, before comparing the settings.
% This ensures that every setting is tested on exactly the same inputs.
signals = zeros(numTrials,l);

for trial = 1:numTrials

    % Generate 256 random values uniformly distributed between 0 and 1.
    s0 = rand(1,l);

    % Transform the signal into the frequency domain.
    % fftshift places zero frequency in the middle of the spectrum.
    S0 = fftshift(fft(ifftshift(s0)));

    % Remove frequencies outside (-pi/4, pi/4).
    % This creates a signal containing only low-frequency content.
    S = S0.*(abs(u)<pi/4);

    % Transform back into the signal domain.
    % real removes tiny imaginary parts caused by numerical rounding.
    signals(trial,:) = real(ifftshift(ifft(fftshift(S))));
end

%% Test each setting on all random signals
for setting = 1:numSettings

    % Select this setting's decomposition depth and bit allocation.
    N = levels(setting);
    bits = bitSettings{setting};

    % Obtain the analysis and reconstruction filters:
    % h0: low-pass analysis filter
    % g0: high-pass analysis filter
    % h1: low-pass reconstruction filter
    % g1: high-pass reconstruction filter
    [h0,g0,h1,g1] = wfilters(wavelets{setting});

    for trial = 1:numTrials

        % Select one original signal from the common test set.
        s = signals(trial,:);

        %% Multilevel analysis: code snippet (A)
        % ad initially contains the original signal.
        % During decomposition, it stores approximation and detail channels.
        ad = s;

        % p is the length of the approximation currently being decomposed.
        p = length(s);

        for cnt = 1:N

            % Split the current approximation into:
            % a: a coarser approximation
            % d: details needed to reconstruct the current approximation
            %
            % dwt filters and downsamples each branch by 2.
            [a,d] = dwt(ad(1:p),h0,g0);

            % Replace the current approximation with its two new channels.
            % Previously calculated detail channels remain unchanged.
            %
            % After level 1: [a1 d1]
            % After level 2: [a2 d2 d1]
            % After level 3: [a3 d3 d2 d1]
            ad(1:p) = [a d];

            % The new approximation has half the previous length.
            p = p/2;
        end

        %% Set up the quantisation matrix
        % Locate each channel inside the packed coefficient vector.
        %
        % The approximation aN and details dN both have length l/2^N.
        % The remaining detail channels double in length towards d1.
        %
        % For l=256 and N=7:
        % channelLengths = [2 2 4 8 16 32 64 128]
        channelLengths = [l/2^N, l./2.^(N:-1:1)];

        % Cumulative sums give the final index of each channel.
        % For N=7: [2 4 8 16 32 64 128 256]
        channelEnds = cumsum(channelLengths);

        % Each channel begins immediately after the previous channel ends.
        % For N=7: [1 3 5 9 17 33 65 129]
        channelStarts = [1, channelEnds(1:end-1)+1];

        % One row per channel:
        %   column 1: number of bits b
        %   column 2: half-range r
        %
        % The supplied quantiser uses step size:
        %   step = 2*r / 2^b
        q = zeros(N+1,2);
        q(:,1) = bits;

        % Determine a suitable range separately for each channel.
        % Use the largest absolute coefficient as the half-range r.
        %
        % This SAME rule is applied to every random signal.
        % The ranges change with the input, but the bit counts stay fixed.
        for channel = 1:N+1
            first = channelStarts(channel);
            last = channelEnds(channel);

            % eps provides a small positive range if all coefficients
            % in this channel are zero, preventing division by zero.
            q(channel,2) = max(max(abs(ad(first:last))),eps);
        end

        %% Quantisation using the function provided by the lab
        % Round each channel's coefficients using its row of q.
        % This is where reconstruction information can be lost.
        %
        % bps is the weighted average number of bits per original sample.
        % Channels with more coefficients contribute more to this average.
        %
        % The lab's bps excludes storage for ranges and other metadata.
        [ad,bps] = quantisead(ad,q);

        %% Multilevel reconstruction: code snippet (B)
        % After analysis, p equals l/2^N.
        % Therefore, ad(1:p) contains aN and ad(p+1:2*p) contains dN.
        for cnt = 1:N

            % Combine the approximation with its matching detail channel.
            % idwt upsamples, filters, and adds the reconstruction branches.
            %
            % For N=3:
            % First iteration:  [a3 d3 d2 d1] becomes [a2 d2 d1]
            % Second iteration: [a2 d2 d1] becomes [a1 d1]
            % Third iteration:  [a1 d1] becomes the reconstructed signal
            %
            % Because coefficients were quantised, the reconstructed
            % signal generally differs slightly from the original.
            ad(1:2*p) = idwt( ...
                ad(1:p),ad(p+1:2*p),h1,g1);

            % The reconstructed approximation is twice as long.
            p = 2*p;
        end

        %% Store the results using the guide's SNR definition
        % ad now contains the reconstructed signal.
        % ad-s is the reconstruction error.
        %
        % A smaller error standard deviation gives a larger SNR.
        % Use the guide's peak/std formula rather than an RMS-based SNR.
        SNRvalues(trial,setting) = ...
            20*log10(max(s)/std(ad-s));

        bpsValues(trial,setting) = bps;

        % Save one example from setting 3 for plotting afterwards.
        % exampleQ shows the ranges calculated for that particular input.
        if setting == 3 && trial == 1
            exampleOriginal = s;
            exampleReconstructed = ad;
            exampleQ = q;
        end
    end
end

%% Summarise performance across all trials
% Calculate one summary value per setting.
% The transpose makes each result a column vector for the table.

% Average SNR over the 1000 signals.
meanSNR = mean(SNRvalues,1)';

% Lowest SNR observed: reveals difficult inputs hidden by the average.
minSNR = min(SNRvalues,[],1)';

% Average bitrate.
% It should be constant within each setting because bit counts and
% channel lengths stay fixed, even though the ranges change.
meanBps = mean(bpsValues,1)';

% Count how many signals failed to reach the 30 dB requirement.
failures = sum(SNRvalues<30,1)';

results = table( ...
    (1:numSettings)',wavelets',levels', ...
    meanSNR,minSNR,meanBps,failures, ...
    'VariableNames', ...
    {'Setting','Wavelet','N','MeanSNR_dB','MinSNR_dB', ...
     'MeanBitsPerSample','Below30dB'});

disp(results);

%% Identify the lowest bitrate that passed every trial
% Find settings for which none of the tested signals fell below 30 dB.
passing = find(failures==0);

if isempty(passing)
    fprintf('No setting passed every trial. Increase bits and repeat.\n');
else
    % Among the passing settings, choose the smallest average bitrate.
    % index is its position within the list "passing".
    [~,index] = min(meanBps(passing));

    % Convert that position into the original setting number.
    selected = passing(index);

    fprintf('\nLowest bitrate passing all %d trials:\n',numTrials);
    fprintf('Setting %d: %s, N = %d\n', ...
        selected,wavelets{selected},levels(selected));

    fprintf('Bits in [aN dN ... d1] order:\n');
    disp(bitSettings{selected}');

    fprintf('Mean SNR: %.2f dB\n',meanSNR(selected));
    fprintf('Minimum SNR: %.2f dB\n',minSNR(selected));
    fprintf('Mean bitrate: %.4f bits/sample\n',meanBps(selected));
end

% Passing these tests demonstrates performance on many inputs.
% It does not prove that the setting passes every possible random signal.

%% Plot SNR over the random trials
% Each curve corresponds to one setting.
% Values below the horizontal line fail the SNR requirement.
figure;
plot(1:numTrials,SNRvalues);
hold on;
yline(30,'r--','30 dB requirement');
grid on;

xlabel('Trial');
ylabel('SNR (dB)');
title('Final task: repeated tests on random signals');

legend('Reference','1.9375 bps','2.0703 bps','2.1328 bps');

%% Plot an example using setting 3
% This always displays setting 3, even if another setting was selected.
figure;

subplot(3,1,1);
plot(exampleOriginal);
title('Setting 3: original signal');
grid on;

subplot(3,1,2);
plot(exampleReconstructed);
title('Setting 3: reconstructed signal');
grid on;

% Plot the difference separately because small errors may be difficult
% to see by comparing the original and reconstructed plots.
subplot(3,1,3);
plot(exampleOriginal-exampleReconstructed);
title('Reconstruction error');
xlabel('Sample');
grid on;

% Display the bit counts and ranges used for this example.
fprintf('\nExample q matrix for setting 3:\n');
disp(exampleQ);
