disp('###########\n')
fprintf('Sampling model for subject: %s\n', SUBJECT_ID);
disp('###########\n')


% Initialize COBRA toolbox and set solver to Gurobi
cd('/gs/gsfs0/users/dluong/cobratoolbox/');
initCobraToolbox(false);

changeCobraSolver('gurobi', 'LP');
changeCobraSolver('gurobi', 'MILP');
changeCobraSolver('gurobi', 'QP');

MEDIUM_FILE = '/gs/gsfs0/users/dluong/ctx/data/mesa/media/tiered_fallback_media.csv';

modelFile = sprintf('%s/%s.mat', MODEL_DIR, SUBJECT_ID);
[model, shouldSkipSampling] = load_constrained_model(modelFile, MEDIUM_FILE);

function [model, shouldSkipSampling] = load_constrained_model(modelFile, mediumFile)
    shouldSkipSampling = false;
    % Read the model once and apply the shared medium constraints.
    model = readCbModel(modelFile);
    % Set all exchanges to zero first, then apply the shared fallback medium.
    fallbackMediumTable = readtable(mediumFile, 'TextType', 'string', 'VariableNamingRule', 'preserve');
    exchangeRxnBool = startsWith(string(model.rxns), 'EX_');
    model.lb(exchangeRxnBool) = 0;
    % model.ub(exchangeRxnBool) = 0;
    fprintf('Applying fallback medium constraints for %s from %s\n', modelFile, mediumFile);
    model = apply_fallback_media(model, fallbackMediumTable, mediumFile, modelFile);

    % Compute max biomass under constrained medium before zeroing objective.
    model = changeObjective(model,'biomass_maintenance');
    sol = optimizeCbModel(model);

    if sol.stat ~= 1 || isempty(sol.f) || ~isfinite(sol.f) || sol.f <= 0
        warning('sample_ctx_mesa_ind:NoGrowthAfterConstraining', ...
            'Model %s had non-positive max biomass after medium constraints (stat=%g, f=%g).', modelFile, sol.stat, sol.f);
        shouldSkipSampling = true;
        return;
    else
        fprintf('Model %s has max biomass %f after medium constraints.\n', modelFile, sol.f);
    end

    model.lb(ismember(model.rxns,'biomass_maintenance')) = 0.80*sol.f;
    model.c(find(model.c)) = 0;
end

function model = apply_fallback_media(model, mediumTable, mediumFile, modelFile)
    if all(ismember(["metabolite", "mediumMaxUptake"], string(mediumTable.Properties.VariableNames)))
        [isMediumRxn, mediumRxnIdx] = ismember(string(mediumTable.metabolite), string(model.rxns));
        model.lb(mediumRxnIdx(isMediumRxn)) = mediumTable.mediumMaxUptake(isMediumRxn);
        % model.ub(mediumRxnIdx(isMediumRxn)) = 0;

        missingMediumRxns = string(mediumTable.metabolite(~isMediumRxn));
        if ~isempty(missingMediumRxns)
            warning('sample_ctx_mesa_ind:MissingMediumRxns', ...
                'Medium reactions not found in %s: %s', modelFile, strjoin(missingMediumRxns, ', '));
        end
    else
        error('sample_ctx_mesa_ind:UnsupportedFallbackMediumFile', ...
            'Fallback medium file %s must contain metabolite and mediumMaxUptake.', mediumFile);
    end
end

function sampleFile = sample(model, modelName, sampleDir, nStepsPerPoint, mediumFile)
    sampleFile = sprintf('%s/%s_samples.csv', sampleDir, modelName);

    % Skip this model if sampling file exists already
    if exist(sampleFile, 'file')
        fprintf('Sampling file already exists for %s. Checking and cleaning if needed...\n', modelName);
        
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

    fprintf('Model %s passed the pre-sampling growth check, proceeding with sampling\n', modelName)

    % Reapply the medium constraints before sampling.
    mediumTable = readtable(mediumFile, 'TextType', 'string');
    exchangeRxnBool = startsWith(string(model.rxns), 'EX_');
    model.lb(exchangeRxnBool) = 0;
    model = apply_fallback_media(model, mediumTable, mediumFile, modelName);

    % Set the desired number of samples to generate
    iterations = 5000;
    options.nStepsPerPoint = nStepsPerPoint; %sampling density 
    options.nPointsReturned = iterations; %number of points returned 
    options.toRound = 1; 
    options.optPercentage = 80; %set desired minimum biomass for all samples
    options.useFastFVA = false; %requires cplex

    % Otherwise sample the model and save samples to file
    samplerName='CHRR';
    try
        [~, samples] = sampleCbModel(model, [], samplerName, options, []);
    catch ME
        warning('sample_ctx_mesa_ind:SamplingFailed', ...
            'Sampling failed for %s: %s', modelName, ME.message);
        return;
    end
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

function cff_correct(inputSampleFile,model,outputSampleFile,mediumFile)
    
    % Skip this subject if samples have already been corrected
    if exist(outputSampleFile, 'file')
        fprintf('CFF corrected sampling file already exists for %s. Checking and cleaning if needed...\n', inputSampleFile)
    
        % Skip correcting samples
        return;
    end

    CFFCorrectTime = tic;

    % Open sample file; reuse the already constrained model.
    sampleTable = readtable(inputSampleFile,'HeaderLines',0, ...
        'ReadVariableNames',true,'VariableNamingRule','preserve');

    % Reapply the medium constraints before CFF correction.
    mediumTable = readtable(mediumFile, 'TextType', 'string');
    exchangeRxnBool = startsWith(string(model.rxns), 'EX_');
    model.lb(exchangeRxnBool) = 0;
    model = apply_fallback_media(model, mediumTable, mediumFile, inputSampleFile);
    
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


disp("###########\n")
fprintf('Start sampling subject %s\n', SUBJECT_ID);

if shouldSkipSampling
    fprintf('Skipping subject %s because constrained FBA had no growth.\n', SUBJECT_ID);
    disp("###########\n")
    return;
end

totalPerSubjTime = tic;

% Specify thinning factor
NSTEPSPERPOINT = 2000;
sampleFile = sprintf('%s/%s_samples.csv', SAMPLE_DIR, SUBJECT_ID);

if exist(sampleFile, 'file')
    fprintf('Sample file already exists for %s; skipping sampling and going straight to CFF correction.\n', SUBJECT_ID)
else
    fprintf('### Generating samples for %s', SUBJECT_ID)
    sampleFile = sample(model, SUBJECT_ID, SAMPLE_DIR, NSTEPSPERPOINT, MEDIUM_FILE);
end

% Run CFF correction, save to same dir
[pathstr, filename, ext] = fileparts(sampleFile);
cffSampleFile = fullfile(pathstr, ['cff_corrected_', filename, ext]);
if exist(cffSampleFile, 'file')
    fprintf('CFF corrected sample already exists for %s; skipping CFF correction.\n', SUBJECT_ID)
    elapsedTotalTime = toc(totalPerSubjTime);
    fprintf('Elapsed time for subject %s: %.2f seconds\n', SUBJECT_ID, elapsedTotalTime)
    disp("###########\n")
    return;
end
fprintf('Started CFF correction on samples for %s\n', SUBJECT_ID)
cff_correct(sampleFile, model, cffSampleFile, MEDIUM_FILE);

% Stop timer and print how long sampling and CFF correction took 
elapsedTotalTime = toc(totalPerSubjTime);
fprintf('Elapsed time for subject %s: %.2f seconds\n', SUBJECT_ID, elapsedTotalTime)
disp("###########\n")



% LEGACY CODE
    % Legacy long-format handling kept for reference only.
    % if all(ismember(["rxns", "mediumMaxUptake"], string(mediumTable.Properties.VariableNames)))
    %     disp('Applying legacy media constraints');
    %     % Legacy long format: one reaction per row.
    %     [isMediumRxn, mediumRxnIdx] = ismember(string(mediumTable.rxns), string(model.rxns));
    %     model.lb(mediumRxnIdx(isMediumRxn)) = mediumTable.mediumMaxUptake(isMediumRxn);
    %     % model.ub(mediumRxnIdx(isMediumRxn)) = 0;
    %
    %     missingMediumRxns = string(mediumTable.rxns(~isMediumRxn));
    %     if ~isempty(missingMediumRxns)
    %         warning('sample_ctx_mesa_ind:MissingMediumRxns', ...
    %             'Medium reactions not found in %s: %s', modelFile, strjoin(missingMediumRxns, ', '));
    %     end
    % end