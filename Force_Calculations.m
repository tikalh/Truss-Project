load('TrussFinal1.mat')
%matrix that force unit vectors will be written two
J = zeros(size(C));
%matrix that vectors will be written to
mags = zeros(1,size(C,2));
%for each joint (row) in C
for row_num = 1:size(C,1)
    joint = C(row_num,:);
    %get indexes for members that this joint is attached to
    members = find(joint);

    %finds other joints connected to current joint
    member_columns = C(:,members);
    [connected_joints,col] = find(member_columns);

    %Force_in_x = zeros(size(connected_joints/2));
    %getts unit vector for force for each connected joint
    for i = 2:2:size(connected_joints,1)
        X_cord1 = X(connected_joints(i));
        X_cord2 = X(connected_joints(i-1));

        Y_cord1 = Y(connected_joints(i));
        Y_cord2 = Y(connected_joints(i-1));
        if connected_joints(i) == row_num
            X_difference = X_cord2-X_cord1;
            Y_difference = Y_cord2-Y_cord1;
        else
            X_difference = X_cord1-X_cord2;
            Y_difference = Y_cord1-Y_cord2;
        end
        %calculate magnitude and add it to magnitudes vector
        mag = sqrt(X_difference^2+Y_difference^2);
        mags(members(i/2)) = mag;
        %x direction
        J(row_num, members(i/2)) = (X_difference)/mag;
        %y direction
        J(size(C,1)+row_num, members(i/2)) = (Y_difference)/mag;
    end
end
%add Sx and Sy onto force calculations
S = [Sx;Sy];
A = [J S];
%calculate load
total_load = sum(L);

%calculate cost
cost=sum(mags)+10*size(C,1);

%Solve for forces
T = inv(A)*L;

%Load/cost ratio

% Find compressed members
T_members = T(1:length(T)-3);
compressed = find(T_members < 0);
comp_lengths = mags(compressed);


%find Rc
Rc = abs(T(compressed)/32);
%determine p_crit
Pnom = 3055 * (comp_lengths.^-2.009);
Pmax = Pnom + 1.36;
Pmin = Pnom - 1.36;
%calculate max loads

nominal = find_max_load(Pnom,Rc,compressed,cost);
max = find_max_load(Pmax,Rc,compressed,cost);
min = find_max_load(Pmin,Rc,compressed,cost);


%print everything
fprintf('EK301, Section A3: Joel Angel Sebastian, Salem Khalifa AlShamsi, Tikal Hollister-Carlson\n')
fprintf('Load: %.0f oz\n',total_load)
fprintf('Member forces in oz\n')

for i = 1:(length(T) - 3)
    if int8(T(i)) > 0
        TC = '(T)';
    elseif int8(T(i)) < 0
        TC = '(C)';
    else
        TC = '';
    end
    fprintf('m%d: %.3f %s\n', i, abs(T(i)), TC);
end



fprintf('Reaction forces in oz\n')
fprintf('Sx1: %.2f\n', abs(T(end - 2)));
fprintf('Sy1: %.2f\n', abs(T(end - 1)));
fprintf('Sy2: %.2f\n', abs(T(end)));
fprintf('The cost of the truss is $%.0f\n', cost)
fprintf('For the nominal case:\n')
fprintf('     Theoretical max load/cost ratio in oz/$: %.2f\n', nominal(3))
fprintf('     Theoretical max load: %.2f\n', nominal(1))
fprintf('     Buckling member: %d\n', nominal(2))
fprintf('For the maximum case:\n')
fprintf('     Theoretical max load/cost ratio in oz/$: %.2f\n', max(3))
fprintf('     Theoretical max load: %.2f\n', max(1))
fprintf('     Buckling member: %d\n', max(2))
fprintf('For the minimum case:\n')
fprintf('     Theoretical max load/cost ratio in oz/$: %.2f\n', min(3))
fprintf('     Theoretical max load: %.2f\n', min(1))
fprintf('     Buckling member: %d\n', min(2))

% Determine Pcrit for each member
Pcrit_nominal = 3055 * (mags.^-2.009); % Nominal buckling strength
Pcrit_upper = Pcrit_nominal + 1.36;    % Upper bound (Pcrit + U_fit)
Pcrit_lower = Pcrit_nominal - 1.36;    % Lower bound (Pcrit - U_fit)

% Display results for all members
fprintf('Member Buckling Strength/Uncertainty (oz):\n');
for i = 1:length(Pcrit_nominal)
    fprintf('T%d: %.2f ± %.2f\n', i, Pcrit_nominal(i), 1.36);
end

%calculate max load function
function [output] = find_max_load(Pcrit,Rc,compressed,cost)
    loads = Pcrit./(Rc');
    max_load = min(loads);
    buckling_member = compressed(find(loads == max_load));
    cost_load_ratio = max_load/cost;
    output = [max_load buckling_member cost_load_ratio];
end
