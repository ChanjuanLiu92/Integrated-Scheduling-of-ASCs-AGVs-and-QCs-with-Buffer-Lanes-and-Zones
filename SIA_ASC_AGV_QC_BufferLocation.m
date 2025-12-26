function [F,Output] = SIA_ASC_AGV_QC_BufferLocation(DataSet,SeqALV,isPlot)
%% SIA
% YYQ: 20200817
dbstop if error
if nargin < 2
    NumJob = 20;
    NumQC = 2;
    NumAGV = 1;
    isPlot = 1;
    
    BBCap = 2;
    fileName = sprintf('%dJob_%dQC_%dALV_Case5_Data.mat',NumJob,NumQC,4);
    load(['.\CaseData\',fileName]);
    DataSet.NumALV = NumAGV;
    DataSet.BBCap = BBCap;
    
    LenCode = NumJob;
    SeqALV = randperm(LenCode); % Initial solution;
    SeqALV = Modify_InSeq_function(NumAGV,NumQC, DataSet.SeqQCq,SeqALV);
end
%% Read dataset
NumJob = DataSet.NumJob;
NumASC = DataSet.NumASC;
NumAGV = DataSet.NumALV;
NumQC = DataSet.NumQC;
NumLoc = DataSet.NumLoc;
BBCap = DataSet.BBCap;
% ABCap = DataSet.ABCap;
IqList = DataSet.IqList;
IsList = DataSet.IsList;
TS = DataSet.TS;
TV = DataSet.TV;
TLoc = DataSet.TLoc;
TALV = DataSet.TALV;
TQ = DataSet.TQ;
TB2L = DataSet.TB2L;
TL2Q = DataSet.TL2Q;
TLoad = DataSet.TLoad;
uniASC = DataSet.uniASC;
SeqQCq = DataSet.SeqQCq;
LocQCq = DataSet.LocQCq;

%% Insertion sequence
% Job-handoled-by-ASC seqeunce
SeqASCs = cell(NumASC,1); % Include row-vectors
for s = 1:NumASC
    setSJob = find(IsList == uniASC(s));
    SeqASCs{s,1} = SeqALV(ismember(SeqALV,setSJob));
end

%% Initialize the internal parameters
lastT2ASC = zeros(1,NumASC); % The ASC starting time of last job
lastT2BuZ = zeros(1,NumASC*BBCap);
lastT2ALV = zeros(1,NumAGV); % The ALV completing time of last job
lastT2BuL = zeros(1,NumLoc); % Assume that the operating positon of QCs are fix
lastT2QC = zeros(1,NumQC);

lastJ2ALV = zeros(1,NumAGV);  % The last job transported by ALV
% lastJ2BuL = zeros(1,NumLoc);
nowJ2ALV = zeros(1,NumAGV);
JobByQC = zeros(1,NumQC);
for q = 1:NumQC
    JobByQC(q) = SeqQCq{q,1}(1,1);
end

%% Initialize the outputs
tS = zeros(NumJob,1);
tV = zeros(NumJob,1);
V2Job = zeros(NumJob,1);
L2Job = zeros(NumJob,1);
enL2Job = zeros(NumJob,1);
tQ = zeros(NumJob,1);
tI = zeros(NumJob,1);
tO = zeros(NumJob,1);

%% Simulation process
nI = 1;
while nI <= NumJob
    %% ASC  operating times
    thisJob = SeqALV(nI); % Inseting job
    indASC = IsList(thisJob); % The assigned ASC
    selASC = find(uniASC == indASC); % The number of assigned ASC
    BloBuList = BBCap*(selASC-1)+(1:BBCap);
    [minBuZVal,minBuZInd] = min(lastT2BuZ(BloBuList)); % Block buffer
    toBBZ = BloBuList(minBuZInd(1,1));
    % -> Compute the completing time of ASC handling job 'thisJob'
    tS(thisJob) = max([lastT2ASC(selASC)+TS(thisJob),minBuZVal(1,1)]);
    % -> Update 1
    lastT2ASC(selASC) = tS(thisJob);
    
    %% ALV operating times
    [minALVVal,minALVInd] = min(lastT2ALV); % Select ALV with earliest avialble time
    selALV = minALVInd(1,1);
    indQC = IqList(thisJob);
    preJob = lastJ2ALV(selALV); % The pre-job
    emptyBufLoc = LocQCq{indQC,1};
    
    % Compute the stating time of ALV transporting job 'thisJob'
    if preJob == 0
        tVpreJ = max([minALVVal(1,1)+TLoad,tS(thisJob)+TLoad]);
    else
        tVpreJ = max([minALVVal(1,1)+TALV(preJob,thisJob)+TLoad,tS(thisJob)+TLoad]);
    end
    
    tV(thisJob) = inf;
    toLoc = 0;
    if ismember(thisJob,JobByQC) && tVpreJ+TV(thisJob) >= lastT2QC(indQC)
        tV(thisJob) = tVpreJ;
    else
        for il = 1:length(emptyBufLoc)
            iLoc = emptyBufLoc(il);
            tVthisJ = max([tVpreJ,lastT2BuL(iLoc)-TB2L(thisJob,iLoc)]);
            if tVthisJ == tV(thisJob) && ~isinf(tVthisJ) && iLoc > toLoc
                toLoc = iLoc; % Select the nearest location of 'toQC'
            elseif tVthisJ < tV(thisJob)
                tV(thisJob) = tVthisJ;
                toLoc = iLoc;
            end
        end
        if toLoc ~= 0
            tI(thisJob) = tV(thisJob)+TB2L(thisJob,toLoc);
        end
    end
    % Update 2
    lastJ2ALV(selALV) = thisJob;
    nowJ2ALV(selALV) = thisJob;
    V2Job(thisJob) = selALV;
    L2Job(thisJob) = toLoc;
    lastT2BuZ(toBBZ) = tV(thisJob);
    
    %% QC operating times
    for toQC = 1:NumQC
        Jobs2QC = SeqQCq{toQC,1};
        sortWJobQC = Jobs2QC(ismember(Jobs2QC,nowJ2ALV));
        if isempty(sortWJobQC)
            continue
        end
        for iJob = sortWJobQC     
            tranALV = find(nowJ2ALV == iJob);
            fromLoc = L2Job(iJob);
            if ismember(iJob,JobByQC)
                % QC handling job 'iJob'
                if fromLoc == 0
                    [mintQ,isEnL] = max([tV(iJob)+TV(iJob),lastT2QC(toQC)]);
                else
                    [mintQ,isEnL] = max([tI(iJob)+TLoc+TL2Q(fromLoc,iJob),lastT2QC(toQC)]);
                end
                tQ(iJob) = mintQ;
                
                % Update 3
                enL2Job(iJob) = isEnL-1;
                lastT2ALV(tranALV) = mintQ;
                lastT2QC(toQC) = mintQ+TQ(iJob);
                nowJ2ALV(tranALV) = 0;
                if fromLoc ~= 0
                    tO(iJob) = mintQ-TL2Q(fromLoc,iJob);
                    lastT2BuL(fromLoc) = tO(iJob);
                end
                % Update 'JobByQC'
                nextJobInd = find(Jobs2QC == iJob)+1;
                if length(Jobs2QC) >= nextJobInd
                    JobByQC(toQC) = Jobs2QC(nextJobInd);
                end
            else
                % Update 4
                if fromLoc ~= 0
                    lastT2BuL(fromLoc) = inf; %lastT2QC(IqList(iJob))+TQ(IqList(iJob));
                end
                lastT2ALV(tranALV) = inf;
            end
        end
    end
    nI = nI + 1;
end

F = max(tQ+TQ);
Output.tS = tS;
Output.tV = tV;
Output.tI = tI;
Output.tO = tO;
Output.tQ = tQ;
Output.V2Job = V2Job;
Output.L2Job = L2Job;
Output.enL2Job = enL2Job;
%% Plot
if isPlot == 1
    figure; ASC_ALV_Gantt_Plot(DataSet,Output,F)
end
end

%% Check feasiblity of the insertion sequence
function SeqALV = Modify_InSeq_function(NumALV,NumQC,SeqQCq,SeqALV)
JobByQC = zeros(1,NumQC);
for q = 1:NumQC
    JobByQC(q) = SeqQCq{q,1}(1,1);
end
Seq2ALV = SeqALV;
Job2QC = JobByQC;
while 1
    if isempty(Seq2ALV)
        break
    end
    Job2ALV = Seq2ALV(1:min(NumALV,length(Seq2ALV)));
    indNonOpt = 0;
    for q = 1:NumQC
        if ismember(Job2QC(q),Job2ALV) && Job2QC(q) ~= 0
            % Update
            Seq2ALV(Seq2ALV == Job2QC(q)) = [];
            indJinQS = find(SeqQCq{q,1} == Job2QC(q));
            if indJinQS < length(SeqQCq{q,1})
                Job2QC(q) = SeqQCq{q,1}(1,indJinQS+1);
            else
                Job2QC(q) = 0;
            end
            % Go to next step
            break
        else
            indNonOpt = indNonOpt+1;
        end
    end
    % Swap first job with the QC waiting job
    if indNonOpt == NumQC
        % Update
        Job1 = Job2ALV(1,randi([1,length(Job2ALV)],1,1)); % Pre-Job in sequence
        wJob2QC  = Job2QC(Job2QC>0);
        Job2 = wJob2QC(1,randi([1,length(wJob2QC)],1,1)); % Sub-Job in sequence
        SeqALV(SeqALV == Job1) = 0;
        SeqALV(SeqALV == Job2) = Job1;
        SeqALV(SeqALV == 0) = Job2;
        Seq2ALV = SeqALV(ismember(SeqALV,Seq2ALV));
    end
end
end

%% Plot: ASC & ALV & QC operating process - Gantt chart
function ASC_ALV_Gantt_Plot(DataSet,Output,F)
% YYQ: 2020-0812
% NumJob = DataSet.NumJob;
NumQC = DataSet.NumQC;
NumALV = DataSet.NumALV;
NumASC = DataSet.NumASC;
IqList = DataSet.IqList;
IsList = DataSet.IsList;
TS = DataSet.TS;
TV = DataSet.TV;
TB2L = DataSet.TB2L;
TL2Q = DataSet.TL2Q;
TLoc = DataSet.TLoc;
TALV = DataSet.TALV;
TQ = DataSet.TQ;

tS = Output.tS;
tV = Output.tV;
tI = Output.tI;
tO = Output.tO;
tQ = Output.tQ;
V2Job = Output.V2Job;
L2Job =Output.L2Job;
enL2Job = Output.enL2Job;

%% ASC stage
uniASC = sort(unique(IsList));
for s = 1:NumASC
    ns = uniASC(s);
    Is = find(IsList == ns);
    for iJob = Is
        x1 = tS(iJob)-TS(iJob);
        y1 = s-0.2;
        w1 = TS(iJob);
        h1 = 0.4;
        rectangle('Position',[x1,y1,w1,h1],'EdgeColor', 'r');
        text(x1+10,y1+0.2,num2str(iJob));
    end
    hold on
end

%% ALV stage
for v = 1:NumALV
    Iv = find(V2Job' == v);
    IvT = sortrows([Iv',tV(Iv)],2);
    Iv = IvT(:,1)';
    for i = 1:length(Iv)
        iJob = Iv(i);
        x2 = tV(iJob);
        y2 = NumASC+1+v-0.2;
        h2 = 0.4;
        if enL2Job(iJob) == 0
            if L2Job(iJob) == 0
                w2 = TV(iJob);
            else
                w2 = TB2L(iJob,L2Job(iJob))+TLoc+TL2Q(L2Job(iJob),iJob);
            end
            rectangle('Position',[x2,y2,w2,h2],'EdgeColor', 'b'); hold on
            text(x2,y2+0.2,num2str(iJob));
        else
            w21 = tI(iJob)-x2;
            rectangle('Position',[x2,y2,w21,h2],'EdgeColor', 'b'); hold on
            text(x2,y2+0.2,num2str(iJob));
            
            x22 = tI(iJob);
            w22 = tO(iJob)-x22;
            rectangle('Position',[x22,y2,w22,h2],'EdgeColor', 'g'); hold on
            text(x22+w22/2,y2+0.2,num2str(L2Job(iJob)));
            
            x23 = tO(iJob);
            w23 = tQ(iJob)-x23;
            rectangle('Position',[x23,y2,w23,h2],'EdgeColor', 'b'); hold on
        end
        if i >=2
            x24 = tQ(Iv(i-1));
            w24 = TALV(Iv(i-1),iJob);
            rectangle('Position',[x24,y2,w24,h2],'EdgeColor', 'k'); hold on
        end
    end
    
end

%% QC stage
for q = 1:NumQC
    Iq = find(IqList == q);
    for iJob = Iq
        x3 = tQ(iJob);
        y3 =  NumASC+1+NumALV+1+q-0.2;
        w3 = TQ(iJob);
        h3 = 0.4;
        rectangle('Position',[x3,y3,w3,h3],'EdgeColor', 'r');
        text(x3+10,y3+0.2,num2str(iJob));
    end
    hold on
end

%% Settings fo figure
title([num2str(length(tS)),' Jobs (F = ',num2str(F),')']);
axis on;  
set(gca,'ytick',1:NumASC+NumALV+NumQC+3); 
Yticklabel = cell(NumASC+NumALV+NumQC+3);
for yl = 1:NumASC+NumALV+NumQC+3
    if yl <= NumASC
        Yticklabel{yl} = ['S',num2str(uniASC(yl))];
    elseif yl == NumASC+1
        Yticklabel{yl} = [];
    elseif yl > NumASC+1 && yl <= NumASC+NumALV+1
        Yticklabel{yl} = ['V',num2str(yl-NumASC-1)];
    elseif yl == NumASC+NumALV+2
        Yticklabel{yl} = [];
    elseif yl > NumASC+NumALV+2 && yl <= NumASC+NumALV+NumQC+2
        Yticklabel{yl} = ['Q',num2str(yl-NumASC-NumALV-2)];
    else
        Yticklabel{yl} = [];
    end
end
set(gca,'yticklabel',Yticklabel);
xlabel('Time(s)')
ylabel('Equipment');
axis([0,inf,0,NumASC+NumALV+NumQC+3])
hold off
end