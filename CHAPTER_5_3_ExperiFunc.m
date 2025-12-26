function ExpResult = CHAPTER_5_3_ExperiFunc(OrdExp)
%% Numerical experiment
% YYQ: 20200819
if nargin < 1
    OrdExp = 5;
end

if OrdExp == 1
    %% Experiment 1 - setting by your hands  

    MIP_ASC_ALV_QC_BufferLocation % 20 jobs
elseif OrdExp == 2
    %% Experiment 2
    % Experiment settings
    NumRun = 10;
    NumJob = 80;
    NumALV = 4;
    NumQC = 2;
    isPlot =0;
    
    TMList = 2:6;
    IterList = 120:20:300;
    % Outputs
    bestV = zeros(length(TMList),length(IterList));
    meanV = zeros(length(TMList),length(IterList));
    allV = cell(length(TMList),length(IterList));
    for itm = 1:length(TMList)
        for iit = 1:length(IterList)
            timeMethod = TMList(itm);
            NumIter = IterList(iit);
            fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
            load(['.\CaseData\',fileName]);
            DataSet.timeMethod = timeMethod;
            DataSet.NumIter = NumIter;
            DataSet.NumALV = NumALV;
            
            allVal = zeros(1,NumRun);
            for ir = 1:NumRun
                allVal(ir) = ANLS_ASC_AGV_QC_BufferLocation(DataSet,isPlot,OrdExp,ir);
            end
            bestV(itm,iit) = min(allVal);
            meanV(itm,iit) = mean(allVal);
            allV{itm,iit} = allVal;
        end
    end
    ExpResult.bestV = bestV;
    ExpResult.meanV = meanV;
    ExpResult.allV = allV;

elseif OrdExp == 3
    %% Experiment 3
    % Experiment settings
    NumRun = 10;
    NumALV = 4;
    NumQC = 2;
    NumIter = 300; 
    timeMethod = 6; 
    isPlot =0;
    
    JobList = [16:4:60,80:20:400]; 
    % Outputs
    ftResult = zeros(length(JobList),8); % MIP-sol,MIP-ctime,ALNS-sol,ALNS-ctime,LB
    allVResult = zeros(length(JobList),NumRun);
    for ij = 1:length(JobList)
        NumJob = JobList(ij);
        fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
        load(['.\CaseData\',fileName]);
        DataSet.timeMethod = timeMethod;
        DataSet.NumIter = NumIter;
        DataSet.NumALV = NumALV;
        
%         % Method - MIP
%         if NumJob <= 60
%             [F,OutSol] = MIP_ASC_AGV_QC_BufferLocation(NumJob,NumQC,NumALV,isPlot,OrdExp);
%             ftResult(ij,1) = F;
%             ftResult(ij,2) = OutSol.sol.solvertime;
%         end
        % Method - ALNS
%         allVal = zeros(1,NumRun);
%         allOut = cell(1,NumRun);
%         for ir = 1:NumRun
%             [bestVal,Output] = ANLS_ASC_AGV_QC_BufferLocation(DataSet,isPlot,OrdExp,ir);
%             allVal(1,ir) = bestVal;
%             allOut{1,ir} = Output;
%         end
%         
%         [minVal,minInd] = min(allVal);
%         ftResult(ij,3) = minVal;
%         ftResult(ij,4) = mean(allVal);
%         
%         minVInd = find(allVal == minVal);
%         minVTime = zeros(size(minVInd));
%         for j = 1:length(minVInd)
%             minVTime(j) = allOut{1,minVInd(j)}.ProgTime;
%         end
%         ftResult(ij,5) = min(minVTime);
%         
% %         ftResult(ij,5) = allOut{1,minInd}.ProgTime;
%         ftResult(ij,6) = allOut{1,minInd}.LBound;
%         allVResult(ij,:) = allVal;
        
        % Method - GA
        DataSet.CF = 0.8;
        DataSet.MF = 0.2;
        DataSet.NumPop = 40;
        DataSet.NumIter = 400;
        DataSet.NumSIter = 100;
        
        allVal = zeros(1,NumRun);
        allOut = cell(1,NumRun);
        for ir = 1:NumRun
            [bestVal,Output] = GA_ASC_AGV_QC_BufferLocation(DataSet,isPlot,OrdExp,ir);
            allVal(1,ir) = bestVal;
            allOut{1,ir} = Output;
        end
        
        [minVal,minInd] = min(allVal);
        ftResult(ij,7) = minVal;
        minVInd = find(allVal == minVal);
        ftResult(ij,8) = allOut{1,minVInd(1)}.ProgTime;

    end
    ExpResult.ftResult = ftResult;
    ExpResult.allVResult = allVResult;
    ExpResult.allOut = allOut;
elseif OrdExp == 4
    %% Experiment 4
    % Sensitivity analysis of the AGV number
    NumRun = 10;
    NumQC = 2;
    NumIter = 300; 
    timeMethod = 6; 
    isPlot =0;
    
    JobList = 80:40:200;
    ALVList = 2:8;
    % Outputs
    ExpResult = zeros(length(JobList),length(ALVList)); % MIP-sol,MIP-ctime,ALNS-sol,ALNS-ctime,LB
    for ij = 1:length(JobList)
        for ia = 1:length(ALVList)
            NumJob = JobList(ij);
            NumALV = ALVList(ia);
            fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
            load(['.\CaseData\',fileName]);
            DataSet.timeMethod = timeMethod;
            DataSet.NumIter = NumIter;
            DataSet.NumALV = NumALV;
            
            allVal = zeros(1,NumRun);
            for ir = 1:NumRun
                allVal(ir) = ANLS_ASC_AGV_QC_BufferLocation(DataSet,isPlot,OrdExp,ir);
            end
            ExpResult(ij,ia) = min(allVal);
        end
    end
elseif OrdExp == 5
    % Sensitivity analysis of the capacity of buffer zone
    %% Experiment 5
    % Experiment settings
    NumRun = 10;
    NumQC = 2;
    NumIter = 400; 
    timeMethod = 6; 
    isPlot = 0;
    
    NumALV = 3;
    JobList = 80:40:200;
    BBCapList = 1:6;
    % Outputs
    ExpResult = zeros(length(JobList),length(BBCapList)); % MIP-sol,MIP-ctime,ALNS-sol,ALNS-ctime,LB
    for ij = 1:length(JobList)
        for ia = 1:length(BBCapList)
            NumJob = JobList(ij);
            BBCap = BBCapList(ia);
            
            fileName = sprintf('%dJob_%dQC_%dALV_Case5_Data.mat',NumJob,NumQC,4);
            load(['.\CaseData\',fileName]);
            DataSet.timeMethod = timeMethod;
            DataSet.NumIter = NumIter;
            DataSet.NumALV = NumALV;
            DataSet.BBCap = BBCap;
            
            allVal = zeros(1,NumRun);
            for ir = 1:NumRun
                allVal(ir) = ANLS_ASC_AGV_QC_BufferLocation(DataSet,isPlot,OrdExp,ir);
            end
            ExpResult(ij,ia) = min(allVal);
        end
    end
    
elseif OrdExp == 6
    % Sensitivity analysis of the AGV speed
     %% Experiment 6
    % Experiment settings
    NumRun = 10;
    NumQC = 2;
    NumIter = 400; 
    timeMethod = 6; 
    isPlot =0;
    
    NumALV = 3;
    JobList = 80:40:200;
    AGVSpeedList = [0.5,0.75,1,1.25,1.5];
    % Outputs
    ExpResult = zeros(length(JobList),length(AGVSpeedList)); % MIP-sol,MIP-ctime,ALNS-sol,ALNS-ctime,LB
    for ij = 1:length(JobList)
        for ia = 1:length(AGVSpeedList)
            NumJob = JobList(ij);
            SpeedRate = AGVSpeedList(ia);
            fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,4);
            load(['.\CaseData\',fileName]);
            DataSet.timeMethod = timeMethod;
            DataSet.NumIter = NumIter;
            DataSet.NumALV = NumALV;
            DataSet.OrdSpeed = ia;
            DataSet.TLoc = DataSet.TLoc*SpeedRate;
            DataSet.TALV = DataSet.TALV*SpeedRate;
            DataSet.TB2L = DataSet.TB2L*SpeedRate;
            DataSet.TL2Q = DataSet.TL2Q*SpeedRate;
            
            allVal = zeros(1,NumRun);
            for ir = 1:NumRun
                allVal(ir) = ANLS_ASC_AGV_QC_BufferLocation(DataSet,isPlot,OrdExp,ir);
            end
            ExpResult(ij,ia) = min(allVal);
        end
    end
    

end

%% Save results
FileName = sprintf('R1_Exp%d_Results.mat',OrdExp);
save(['.\Result\Exp',num2str(OrdExp),'\',FileName],'ExpResult');

end
