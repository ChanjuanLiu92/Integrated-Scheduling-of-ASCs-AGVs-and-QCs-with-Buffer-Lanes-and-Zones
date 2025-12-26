function [bestVal,Output,DataSet] = MIP_ASC_AGV_QC_BufferLocation(NumJob,NumQC,NumALV,isPlot,OrdExp)
% Test a case
%% ALNS
if nargin < 4
    [bestVal,Output,DataSet] = MIP_ASC_AGV_QC_BufferLocation_main(20,2,4,1);
    OrdExp = 0;
else
    [bestVal,Output,DataSet] = MIP_ASC_AGV_QC_BufferLocation_main(NumJob,NumQC,NumALV,isPlot);
end

%% Lower bound
LBound = LBound_ASC_ALV_QC_BufferLocation(DataSet);
Output.LBound = LBound;

%% Save
if OrdExp > 2
    fileName = sprintf('MIP_Exp%d_J%d_Q%d_V%d_Result.mat',OrdExp,NumJob,NumQC,NumALV);
    save(['.\Result\Exp',num2str(OrdExp),'\',fileName],'bestVal','Output');
end

Gap = 100*(bestVal-LBound)/LBound;
fprintf('---------> BestObj:%.2f - LowerBd:%.2f - Gap:%.2f%% - RunTime:%.2fs <---------\n',bestVal,LBound,Gap,Output.sol.solvertime);
end

function [bestVal,Output,DataSet] = MIP_ASC_AGV_QC_BufferLocation_main(NumJob,NumQC,NumALV,isPlot)
%% Model for Section three, Chapter five
% YYQ: 20200715
dbstop if error
fprintf('---------<< RUN: MIP_ASC_AGV_QC_BufferLocation(%d,%d,%d,%d) >>----------\n',NumJob,NumQC,NumALV,isPlot);

%% Read numerical case data
fileName = sprintf('%dJob_%dQC_%dALV_CaseData.mat',NumJob,NumQC,NumALV);
load(['.\CaseData\',fileName]);
DataSet.timelimit = 360;
DataSet.verbose = 2;

NumJob = DataSet.NumJob;
NumASC = DataSet.NumASC;
NumALV = DataSet.NumALV;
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

I = 1:NumJob;
IO = 1:NumJob+1;
IF = [1:NumJob,NumJob+2];
M = 100000;

% Job-handled-by-QC sequence
Pij = zeros(NumJob,NumJob);
for q = 1:NumQC
    sortQJob = SeqQCq{q,1};
 for i = 1:length(sortQJob)-1
     for j = i+1:length(sortQJob)
         Pij(sortQJob(i),sortQJob(j)) = 1;
     end
 end
end

%% Variables
ail = binvar(NumJob,NumLoc,'full');

yij = binvar(NumJob,NumJob,'full');
xij = binvar(NumJob+2,NumJob+2,'full');
zij = binvar(NumJob,NumJob,'full');
wij = binvar(NumJob,NumJob,'full');

tSi = sdpvar(NumJob,1,'full');
tVi = sdpvar(NumJob,1,'full');
tQi = sdpvar(NumJob,1,'full');
tIi = sdpvar(NumJob,1,'full');
tOi = sdpvar(NumJob,1,'full');
% f = sdpvar(1,1,'full');

%% Model
f = max(tQi+TQ);
CX = [];

% Function-1-ASCJob
for s = 1:NumASC
    Is = find(IsList == uniASC(s));
    for i = Is
        for j = Is
            if i ~= j
                CX = [CX; tVi(j) >= tVi(i)+M*(yij(i,j)-1)];
                CX = [CX; yij(i,j)+yij(j,i) == 1];
                CX = [CX; tSi(j) >= tSi(i)+TS(j)+M*(yij(i,j)-1)];
            else
                CX = [CX; yij(i,j) == 0];
            end
        end
    end
end
for i = I
    CX = [CX; tSi(i) >= TS(i)];
    CX = [CX; tVi(i) >= tSi(i)+TLoad];
end

% Function-2-BlockBuffer
for s = 1:NumASC
    Is = find(IsList == uniASC(s));
    for j = Is
        for i = Is
            if i ~= j
                CX = [CX; tSi(j) >= tVi(i)+M*(zij(i,j)-1)];
                CX = [CX; tSi(j) <= tVi(i)+M*zij(i,j)];
                else
                CX = [CX; wij(i,j) == 0];
            end
        end
        CX = [CX; sum(yij(Is,j),1)-sum(zij(Is,j),1) <= BBCap-1];
    end
end

% Function-3-ALVJob
CX = [CX; sum(xij(NumJob+1,IF)) == NumALV];
CX = [CX; sum(xij(IO,NumJob+2)) == NumALV];
for j = 1:NumJob
    CX = [CX; sum(xij(IO,j))-xij(j,j) == 1];
    CX = [CX; sum(xij(j,IF))-xij(j,j) == 1];
end
for i = 1:NumJob
    for j = 1:NumJob
        if i ~= j
            CX = [CX; tVi(j) >= tQi(i)+(TALV(i,j)+TLoad)*xij(i,j)+M*(xij(i,j)-1)];
        end
    end
    CX = [CX; tQi(i) >= tVi(i)+TV(i)];
    CX = [CX; tQi(i) <= tVi(i)+TV(i)+M*sum(ail(i,:))];
end

% Function-4-QCSequence
for q = 1:NumQC
    Pq = SeqQCq{q,1};
    for iQ = 1:length(Pq)-1
        i = Pq(iQ);
        j = Pq(iQ+1);
        CX = [CX; tQi(j) >= tQi(i)+TQ(i)];
    end
end

% Function-5-ApronBuffer
for i = 1:NumJob
    q = IqList(i);
    lset = find(LocQCq{q,1} == 1);
    CX = [CX; tIi(i) == tVi(i)+ail(i,lset)*TB2L(i,lset)'];
    CX = [CX; tOi(i) >= tIi(i)+TLoc];
    CX = [CX; tQi(i) == tOi(i)+ail(i,lset)*TL2Q(lset,i)];
    CX = [CX; sum(ail(i,lset)) <= 1];
    CX = [CX; sum(ail(i,setdiff(1:NumLoc,lset))) <= 0];
end

for i = 1:NumJob
    for j = 1:NumJob
        if i == j
            continue
        end
        CX = [CX; tIi(j) >= tOi(i)+M*(wij(i,j)-1)];
        
        q1 = IqList(i);
        lset1 = find(LocQCq{q1,1} == 1);
        q2 = IqList(j);
        lset2 = find(LocQCq{q2,1} == 1);
        for l = 1:min(lset1,lset2)
            CX = [CX; wij(i,j)+wij(j,i) >= ail(i,l)+ail(j,l)-1];
            CX = [CX; wij(i,j)+wij(j,i) <= 0.5*(ail(i,l)+ail(j,l))];
        end
    end
end

CX = [CX; tIi >= 0];
CX = [CX; tOi >= 0];
CX = [CX; tQi >= 0];

%% Result 
% opt = sdpsettings('solver','gurobi');
% opt.gurobi.TimeLimit = 1200;
opt = sdpsettings('solver','cplex');
opt.cplex.timelimit = DataSet.timelimit;
opt.verbose = DataSet.verbose;
% opt.verbose = NT_DATA.verbose;
sol = optimize(CX,f,opt);

bestVal = double(f);
A = round(double(ail));
Y = round(double(yij)); % ASC
X = round(double(xij)); % AGV
Z = round(double(zij)); 
W = round(double(wij));
tS = double(tSi); % Completing time
tV = double(tVi); % Starting time
tQ = double(tQi); % Starting time
tI = double(tIi);
tO = double(tOi);

% Job-to-ALV assignments
Ojob2V = find(X(NumJob+1,:) == 1);
V2Job = zeros(NumJob,1);
for v = 1:NumALV
    preJ2V = Ojob2V(v);
    V2Job(preJ2V) = v;
    while 1
        nextJ2V = find(X(preJ2V,:) == 1);
        if nextJ2V == NumJob+2
            break
        else
            preJ2V = nextJ2V;
            V2Job(preJ2V) = v;
        end
    end
end

% If that the ALV parks at a buffer location 
L2Job = zeros(NumJob,1);
enL2Job = zeros(NumJob,1);
for i = 1:NumJob
    if ismember(1,A(i,:))
        L2Job(i) = find(A(i,:) == 1);
        if tI(i)+TLoc == tO(i)
            enL2Job(i) = 0;
        else
            enL2Job(i) = 1;
        end
    end
end

Output.sol = sol;
Output.bestVal = bestVal;
Output.A = A;
Output.Y = Y;
Output.X = X;
Output.Z = Z;
Output.W = W;
Output.tS = tS;
Output.tV = tV;
Output.tI = tI;
Output.tO = tO;
Output.tQ = tQ;
Output.L2Job = L2Job;
Output.V2Job = V2Job;
Output.enL2Job = enL2Job;

%% Plot & Check
if isPlot == 1
    figure
    ASC_ALV_Gantt_Plot(DataSet,Output,bestVal)
end
end

%% Compute LB
function LBound = LBound_ASC_ALV_QC_BufferLocation(DataSet)
% Low-Bound for Section three, Chapter five
% YYQ: 20200828

NumQC = DataSet.NumQC;
NumJob = DataSet.NumJob;
NumASC = DataSet.NumASC;

IsList = DataSet.IsList;
uniASC = DataSet.uniASC;
TS = DataSet.TS;
TV = DataSet.TV;
TQ = DataSet.TQ;
TLoad = DataSet.TLoad;
SeqQCq = DataSet.SeqQCq;

tS = zeros(NumJob,1);
tQ = zeros(NumJob,1);

%% Lowre bound approach
for s = 1:NumASC
    JobByASC = find(IsList == uniASC(s));
    % SortJByS = SeqALV(ismember(SeqALV,JobByASC));
    for q = 1:NumQC
        JobByQC = SeqQCq{q,1};
        SortJByS = JobByQC(ismember(JobByQC,JobByASC));
        if isempty(SortJByS)
            continue
        end
        tS(SortJByS(1)) = TS(SortJByS(1));
        if length(SortJByS) >= 2
            for i = 2:length(SortJByS)
                tS(SortJByS(i)) = tS(SortJByS(i-1))+TS(SortJByS(i));
            end
        end
    end
end

tVC = tS + TLoad + TV;

for q = 1:NumQC
    JobByQC = SeqQCq{q,1};
    tQ(JobByQC(1)) = tVC(JobByQC(1));
    for j = 2:length(JobByQC)
        tQ(JobByQC(j)) = max(tQ(JobByQC(j-1))+TQ(JobByQC(j-1)),tVC(JobByQC(j)));
    end
end

LBound = max(tQ+TQ);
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
%         rectangle('Position',[x1,y1,w1,h1],'EdgeColor', 'r','FaceColor', [0 .6 .2]);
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
            %         rectangle('Position',[x2,y2,w2,h2],'EdgeColor', 'b','FaceColor', [0 .6 .4]);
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
%         rectangle('Position',[x1,y1,w1,h1],'EdgeColor', 'r','FaceColor', [0 .6 .2]);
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