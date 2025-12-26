%% Generate dataset for Section three, Chapter five
% Date: 20200715
% Author: YYQ
dbstop if error

load('OriginDataset.mat')
%% Input
% load('dataset_box_20blocks.mat')
mInfoBox = mOrigData;
NumJob =size(mInfoBox,1);
NumQC = 10; 
NumBlock = 20;
ASCHspeed = 3;
ASCVspeed = 2;
HoldTime = 40;

ALVspeed = 6;

QCX = [307,269,155,346,70,192,174,290,219,116];
BlockX = ((1:NumBlock)'-1)*34+15;
RoadX = 15+[-15,34*((1:NumBlock)-1),15+34*(NumBlock-1)];
Width = 120;

NumLoc = NumBlock*2;
LocatX = [17*(0:2:NumLoc-1);17*(1:2:NumLoc-1)-1];
LocatX = LocatX(:);

%% Output
% vTimeQC = zeros(NumJob,1);
vTimeASC = zeros(NumJob,1);
mTimeB2Q = zeros(NumBlock,NumQC);
mTimeQ2B = zeros(NumQC,NumBlock);
%% Compute ASC operating time
for iJob = 1:NumJob
coorY = mInfoBox(iJob,7);
coorZ = mInfoBox(iJob,8);

T1 = coorY/ASCHspeed; % Move to the target position
T2 = HoldTime+((12-1.2-coorZ)/ASCVspeed)*2; % Grap and pick-up the contianer
T3 = coorY/ASCHspeed; % Move to the buffer
T4 = HoldTime+((12-1.2)/ASCVspeed)*2;
vTimeASC(iJob,1) = T1+T2+T3+T4;
end

%% Generate QC operating time
% vTimeQC = randi([100,140],NumJob,1); 


%% Calculate ALV moving time between Block and QC

% The AGV travelling times from QCs to Blocks
for iQC = 1:NumQC
    Xq = QCX(iQC);
    for iBlock = 1:NumBlock
        Xb = BlockX(iBlock);
        % Ensure the road of shortest path for the full-ALV
        XrF = max(RoadX(RoadX <= min(Xq,Xb)));
        TimeB2R = abs(Xb-XrF)/ALVspeed;
        TimeR2Q = abs(Xq-XrF)/ALVspeed;
        mTimeB2Q(iBlock,iQC) = TimeB2R+Width/ALVspeed+TimeR2Q;
        % Ensure the road of shortest path for the full-ALV
        XrE = max(RoadX(RoadX >= max(Xq,Xb)));
        TimeQ2R = abs(Xq-XrE)/ALVspeed;
        TimeR2B = abs(Xb-XrE)/ALVspeed;
        mTimeQ2B(iQC,iBlock) = TimeR2B+Width/ALVspeed+TimeQ2R;
    end
end

%% Calculate ALV moving time among BLock, Buffer-Loc and QC

% Location-to-QC assignment
Loc2QC = zeros(NumLoc,NumQC);
for iQC = 1:NumQC
    for iLoc = 1:NumLoc
        if QCX(iQC) >= LocatX(iLoc)
           Loc2QC(iLoc,iQC) = 1; 
        end
    end
end

% Find the nearest road for Buffer-Location 'l'
vRoad2L = zeros(NumLoc,1);
mTimeB2L = zeros(NumBlock,NumLoc);
mTimeL2Q = zeros(NumLoc,NumQC);
mLoc2Q = zeros(NumLoc,NumQC);
for iLoc = 1:NumLoc
    Xl = LocatX(iLoc);
    XrL = max(RoadX(RoadX <= Xl));
    vRoad2L(iLoc,1) = find(RoadX == XrL);
    % From block to location
    for iBlock = 1:NumBlock
        Xb = BlockX(iBlock);
        XrbL = max(RoadX(RoadX <= min(Xl,Xb)));
        TimeB2R = abs(Xb-XrbL)/ALVspeed;
        TimeR2L = abs(Xl-XrbL)/ALVspeed;
        mTimeB2L(iBlock,iLoc) = TimeB2R+Width/ALVspeed+TimeR2L;
    end
    % From location to QC
    for iQC = 1:NumQC
        Xq = QCX(iQC);
        if Xq >= Xl+14
            mTimeL2Q(iLoc,iQC) = abs(Xl+14-Xq)/ALVspeed;
            mLoc2Q(iLoc,iQC) = 1;
        else
            mTimeL2Q(iLoc,iQC) = inf;
        end
    end
end

