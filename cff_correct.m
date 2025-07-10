function cff_correct(sampleName,modelName,fileDir,outPref)

initCobraToolbox;

% Open sample and model
sampleTable = readtable([fileDir,sampleName],'HeaderLines',0, ...
    'ReadVariableNames',true,'VariableNamingRule','preserve');
model = readCbModel([fileDir,modelName]);

model = changeObjective(model,'biomass_maintenance');
sol = optimizeCbModel(model);
model.lb(ismember(model.rxns,'biomass_maintenance')) = 0.85*sol.f;
model.c(find(model.c)) = 0;

sampleCell = table2cell(sampleTable(:,2:end));
V0 = cell2mat(sampleCell)';
C = zeros(size(V0));
SConsistentRxnBool=model.SConsistentRxnBool;
[Vthermo,thermoConsistentFluxBool] = cycleFreeFlux(V0, C, model, SConsistentRxnBool);

index = sampleTable.Properties.VariableNames(2:end);
newV = num2cell(Vthermo);
cffSamples = cell2table(newV');
cffSamples.Properties.VariableNames = index;
writetable(cffSamples,[fileDir,outPref,'_1e4.csv']);

end