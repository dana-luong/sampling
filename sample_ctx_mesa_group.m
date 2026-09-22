fprintf('###########\n')
fprintf('Sampling model for group model: %s\n', MODEL_FILE);
fprintf('###########\n')

% Initialize COBRA toolbox and set solver to Gurobi
cd('/gs/gsfs0/users/dluong/cobratoolbox/');
initCobraToolbox(false);

changeCobraSolver('gurobi' , 'all' );

MEDIUM_FILE = '/gs/gsfs0/users/dluong/ctx/data/mesa/media/tiered_fallback_media.csv';

function sampleFile = sample(modelFile, modelPrefix, sampleDir, minBiomassProp, nStepsPerPoint, mediumFile)
    % Build output sample file from sample directory, model prefix, and
    % sampling settings
    sampleFile = fullfile(sampleDir, sprintf('%s_samples.csv', modelPrefix));
    
    % Skip this model if sampling file exists already
    if exist(sampleFile, 'file')
        fprintf('Sampling file already exists for %s. Checking and cleaning if needed...\n', modelPrefix);
        
        % Read the existing file
        try
            T = readtable(sampleFile, 'ReadVariableNames', true);
    
            % Check and remove 'OriginalVariableNames' column if it exists
            if any(strcmp(T.Properties.VariableNames, 'OriginalVariableNames'))
                fprintf('Removing OriginalVariableNames column and resaving %s\n', sampleFile);
                T = removevars(T, 'OriginalVariableNames');
                writetable(T, sampleFile);
            end
        catch ME
            warning(ME.identifier, 'Could not read or process existing sample file: %s', ME.message);
        end
    
        % Skip generating samples
        return;
    end

    sampleTime = tic;
    % Read in model
    model = readCbModel(modelFile);

    % Reapply the fallback medium exchange constraints used during sampling.
    mediumTable = readtable(mediumFile, 'TextType', 'string');
    exchangeRxnBool = startsWith(string(model.rxns), 'EX_');
    model.lb(exchangeRxnBool) = 0;
    % model.ub(exchangeRxnBool) = 0;

    [isMediumRxn, mediumRxnIdx] = ismember(string(mediumTable.metabolite), string(model.rxns));
    model.lb(mediumRxnIdx(isMediumRxn)) = mediumTable.mediumMaxUptake(isMediumRxn);
    % model.ub(mediumRxnIdx(isMediumRxn)) = 0;

    sol=optimizeCbModel(model);
    % Skip sampling this model if no biomass (something wrong with model)
    if sol.f <= 0 || sol.stat ~= 1
        fprintf('Model %s had 0 biomass or no optimal solution found, skipping sampling\n', modelPrefix)
        return;
    end

    % Set the desired number of samples to generate
    iterations = 5000;
    options.nStepsPerPoint = nStepsPerPoint; %sampling density 
    options.nPointsReturned = iterations; %number of points returned 
    options.toRound = 1; 
    options.optPercentage = minBiomassProp; %set desired minimum biomass for all samples
    options.useFastFVA = false; %requires cplex

    % Otherwise sample the model and save samples to file
    samplerName='CHRR';
    [~, samples] = sampleCbModel(model, [], samplerName, options, []);
    samplesTable = array2table(samples, 'RowNames', model.rxns);
    samplesTableT = rows2vars(samplesTable);

    % Prepare header and data, skip the first column
    % (OriginalVariableNames)
    outputCell = [samplesTableT.Properties.VariableNames(2:end); table2cell(samplesTableT(:, 2:end))];
    
    % Write to CSV
    writecell(outputCell, sampleFile);

    elapsedSampleTime = toc(sampleTime);
    fprintf('Elapsed time for sampling: %.2f seconds\n', elapsedSampleTime)
end

function cff_correct(inputSampleFile,modelFile,modelPrefix,outputSampleFile,mediumFile)
    
    % Skip this subject if samples have already been corrected
    if exist(outputSampleFile, 'file')
        fprintf('CFF corrected sampling file already exists for model %s, skipping...\n', modelPrefix)
    
        % Skip correcting samples
        return;
    end

    CFFCorrectTime = tic;

    % Open sample and model
    sampleTable = readtable(inputSampleFile,'HeaderLines',0, ...
        'ReadVariableNames',true,'VariableNamingRule','preserve');
    model = readCbModel(modelFile);

    % Reapply the fallback medium exchange constraints used during sampling.
    mediumTable = readtable(mediumFile, 'TextType', 'string');
    exchangeRxnBool = startsWith(string(model.rxns), 'EX_');
    model.lb(exchangeRxnBool) = 0;
    % model.ub(exchangeRxnBool) = 0;

    [isMediumRxn, mediumRxnIdx] = ismember(string(mediumTable.metabolite), string(model.rxns));
    model.lb(mediumRxnIdx(isMediumRxn)) = mediumTable.mediumMaxUptake(isMediumRxn);
    % model.ub(mediumRxnIdx(isMediumRxn)) = 0;

    missingMediumRxns = string(mediumTable.metabolite(~isMediumRxn));
    if ~isempty(missingMediumRxns)
        warning('sample_ctx_mesa_group:MissingMediumRxns', ...
            'Medium reactions not found in %s: %s', modelPrefix, strjoin(missingMediumRxns, ', '));
    end

    model = changeObjective(model,'biomass_maintenance');
    sol = optimizeCbModel(model);
    model.lb(ismember(model.rxns,'biomass_maintenance')) = 0.80*sol.f;
    model.c(find(model.c)) = 0;
    
    sampleCell = table2cell(sampleTable);
    V0 = cell2mat(sampleCell)';
    C = zeros(size(V0));
    SConsistentRxnBool=model.SConsistentRxnBool;
    sprintf('Starting cycleFreeFlux for %s', inputSampleFile)
    [Vthermo,~] = cycleFreeFlux(V0, C, model, SConsistentRxnBool);
    
    index = sampleTable.Properties.VariableNames(1:end);
    newV = num2cell(Vthermo);
    cffSamples = cell2table(newV');
    cffSamples.Properties.VariableNames = index;
    writetable(cffSamples,outputSampleFile);
    elapsedCffTime = toc(CFFCorrectTime);
    fprintf('Elapsed time for CFF correction: %.2f seconds\n', elapsedCffTime)
end
% Extract model prefix from the full model filepath
[~, MODEL_PREFIX, ~] = fileparts(MODEL_FILE);

fprintf('###########\n')
fprintf('Start sampling subject %s\n', MODEL_PREFIX);

totalPerSubjTime = tic;

% Set default sampling parameters
if ~exist('OPT_BIOMASS_PERCENT', 'var')
    OPT_BIOMASS_PERCENT = 80; 
end
if ~exist('NSTEPSPERPOINT', 'var')
    NSTEPSPERPOINT = 2000; 
end

% Make the output sample directory if it doesn't exist yet
if ~exist(OUTPUT_DIR, 'dir')
    mkdir(OUTPUT_DIR);
end

% Specify how many attempts to try sampling
maxAttempts = 2;
for attempt = 1:maxAttempts
    try
        fprintf('### Generating samples for %s, attempt: %d\n', MODEL_PREFIX, attempt)
        % Generate samples - parameters defined and passed through
        % the submission script
        sampleFile = sample(MODEL_FILE, MODEL_PREFIX, OUTPUT_DIR, OPT_BIOMASS_PERCENT, NSTEPSPERPOINT, MEDIUM_FILE);
        % Run CFF correction, save to same dir
        [pathstr, filename, ext] = fileparts(sampleFile);
        cffSampleFile = fullfile(pathstr, ['cff_corrected_', filename, ext]);
        fprintf('Started CFF correction on samples for %s\n', MODEL_PREFIX)
        cff_correct(sampleFile, MODEL_FILE, MODEL_PREFIX, cffSampleFile, MEDIUM_FILE);
        break
    catch ME
        fprintf('Failed to sample for %s with error %s\n', MODEL_PREFIX, ME.message)
    end
end
% Stop timer and print how long sampling and CFF correction took 
elapsedTotalTime = toc(totalPerSubjTime);
fprintf('Elapsed time for subject %s: %.2f seconds\n', MODEL_PREFIX, elapsedTotalTime)
fprintf('###########\n')
