%restr.
global L;
L = 1250;
global span;
span = 1200;
global support_L;
support_L = (L - 1200)/2;
global l_locom;
l_locom = 960;
global wheels_on_the_locom;
wheels_on_the_locom = [52, 52 + 176, 52 + 176 + 164, 52 + 176 * 2 + 164, 52 + 176 * 2 + 164 * 2, 52 + 176 * 3 + 164 * 2];
global loads_case_1;
loads_case_1 = [[], repelem(400/6, 6)];
global loads_case_2;
loads_case_2 = [135/2, 135/2,135/2, 135/2, 182/2, 182/2];
global load_case_2_increases;
load_case_2_increases = [1.1, 1, 1.39];
global area_mat;
area_mat = 813 * 1016;
%area reserved for reinforcing splice, leftover in case we mess up, etc. 
global area_reinforcemnets;
area_reinforcemnets = 200 * 50 * 4;
%distance between webs = distance between wheels on locomotive
global dist_btw_webs;
dist_btw_webs = 75;
global mat_thick;
mat_thick = 1.27;


%envelope function that calculates maximum value of shear and moment at each point on the bridge, for a given load
function [points, env_V, env_M] = envelope(loads)
    global L span support_L l_locom wheels_on_the_locom;
    points = 0:1:L;
    env_V = zeros(size(points));
    env_M = zeros(size(points));
    %check both direction going forwards (0) and backwards (1).
    for dir = 0:1
        P = loads;
        if dir == 1
            P = flip(P);
        end
        %check the case of the front wheel of the locomotive at every
        %point where part of the locomotive is on the bridge
        for front_x = 0:1:(L + l_locom)
            %dist of wheels from left support
            x_wheels = front_x - wheels_on_the_locom;
            on = x_wheels >= 0 & x_wheels <= L;
            if any(on)
                x_on = x_wheels(on);
                p_on = P(on);
                %using sum of moments about right = 0 find vertical
                %reaction on left
                reactionLeft = sum(p_on .* (support_L + span - x_on)) / span;
                reactionRight = sum(p_on .* ( x_on - support_L)) / span;
                %calc both shear & moment by using reaction Left then
                %subtracting point loads
                shearValues = zeros(size(points));
                shearValues(points >= support_L) = reactionLeft;
                for i = 1:length(x_on)
                    shearValues(points >= x_on(i)) = shearValues(points >= x_on(i)) - p_on(i);
                end
                shearValues(points >= support_L + span) = shearValues(points >= support_L + span) + reactionRight;
                momentValues = cumtrapz(points, shearValues);
                env_V(abs(shearValues) > abs(env_V)) = shearValues(abs(shearValues) > abs(env_V));
                env_M(abs(momentValues) > abs(env_M)) = momentValues(abs(momentValues) > abs(env_M));
            end
        end
    end
end


%geometry functions --> one for each geometry. calculate values needed for fos that are specific to each design and 
%dependent on geometry. These values are y_bar, I, Q, cross-sectional area, and parts of each geometry used for each buckling case. 

function [y_bar, I, Q, area, cases] = geom_d0(top_layers, top_width, total_height, glue_tab_width)
    global mat_thick;
    global dist_btw_webs;
    top_t = top_layers * mat_thick;
    btm_width = dist_btw_webs + mat_thick;
    h_web = total_height - top_t - mat_thick;
    A1 = btm_width * mat_thick; y1 = mat_thick/2;
    A2 = 2 * mat_thick * h_web; y2 = mat_thick + h_web/2;
    A3 = top_width * top_t; y3 = total_height - top_t/2;
    A4 = 2 * glue_tab_width * mat_thick; y4 = total_height - top_t - mat_thick/2;
    area = A1 + A2 + A3 + A4;
    sumAiYi = A1 * y1 + A2 * y2 + A3 * y3 + A4 * y4;
    y_bar = sumAiYi/area;
    I = (btm_width* mat_thick^3)/12 + A1 * (y1 - y_bar) ^2 +...
        (2 * mat_thick * h_web^3)/12 + A2 * (y2 - y_bar)^2 + ...
        (top_width * top_t^3)/12 + A3 * (y3 - y_bar)^2+...
        (2 * glue_tab_width *mat_thick^3)/12+A4 * (y4- y_bar)^2;
    h_above = total_height - top_t - y_bar;
    Q = A3 * (y3 - y_bar) + A4 * (y4-y_bar) + mat_thick * h_above^2;
    %cases are case 1 = bottom, case 2 = top to the right of the webs, case
    %3 = webs
    %cases = [case 1, case 2, case 3] = [[t, b], [t,b], [t,b]].
    %overshooting with b a little bit but better safe than sorry.
    
    cases = [mat_thick * top_layers, dist_btw_webs; mat_thick * top_layers, (top_width - dist_btw_webs)/2; mat_thick, (total_height - (top_layers + 1) * mat_thick) - y_bar];
    end

function [y_bar, I, Q, area, cases] = geom_ibeam(top_layers, top_width, total_height, glue_tab_width, btm_width, web_layers)
    global mat_thick;
    top_t = top_layers * mat_thick;
    web_t = web_layers * mat_thick;
    h_web = total_height - top_t - mat_thick;
    A1 = btm_width * mat_thick; y1 = mat_thick/2;
    A2 = web_t * h_web; y2 = mat_thick + h_web/2;
    A3 = top_width * top_t; y3 = total_height - top_t/2;
    A4 = web_layers * glue_tab_width * mat_thick; y4 = total_height - top_t - mat_thick/2;
    A5 = web_layers * glue_tab_width * mat_thick; y5 = mat_thick + mat_thick/2;
    area = A1 + A2 + A3 + A4 + A5;
    sumAiYi = A1 * y1 + A2 * y2 + A3 * y3 + A4 * y4 + A5 * y5;
    y_bar = sumAiYi/area;
    I = (btm_width * mat_thick^3)/12 + A1 * (y1 - y_bar)^2 + ...
        (web_t * h_web^3)/12 + A2 * (y2 - y_bar)^2 + ...
        (top_width * top_t^3)/12 + A3 * (y3 - y_bar)^2 + ...
        (web_layers * glue_tab_width * mat_thick^3)/12 + A4 * (y4 - y_bar)^2 + ...
        (web_layers * glue_tab_width * mat_thick^3)/12 + A5 * (y5 - y_bar)^2;
    h_above = total_height - top_t - y_bar;
    Q = A3 * (y3 - y_bar) + A4 * (y4 - y_bar) + web_t * h_above^2 / 2;
    %cases = [[t, b]; [t, b]; [t, b]], case 1 does not exist for an I beam (no plate between two webs), so it is NaN
    cases = [NaN, NaN; top_t, (top_width - web_t)/2; web_t, total_height - top_t - y_bar];
end

%geom_pi doesn't calculate bottom --> unneccesary for calculations later as
%max forces are all over span
function [y_bar, I, Q, area, cases] = geom_pi(top_layers, top_width, total_height, glue_tab_width)
    global mat_thick;
    global dist_btw_webs;
    top_t = top_layers * mat_thick;
    h_web = total_height - top_t;
    A1 = top_width * top_t; y1 = total_height - top_t/2;
    A2 = 2 * mat_thick * h_web; y2 = h_web/2;
    A3 = 2 * glue_tab_width * mat_thick; y3 = total_height - top_t - mat_thick/2;
    area = A1 + A2 + A3;
    sumAiYi = A1 * y1 + A2 * y2 + A3 * y3;
    y_bar = sumAiYi/area;
    I = (top_width * top_t^3)/12 + A1 * (y1 - y_bar)^2 + ...
        (2 * mat_thick * h_web^3)/12 + A2 * (y2 - y_bar)^2 + ...
        (2 * glue_tab_width * mat_thick^3)/12 + A3 * (y3 - y_bar)^2;
    h_above = total_height - top_t - y_bar;
    Q = A1 * (y1 - y_bar) + A3 * (y3 - y_bar) + mat_thick * h_above^2;
    %case 1 = top flange between the webs, case 2 = overhang, case 3 = webs
    cases = [top_t, dist_btw_webs; top_t, (top_width - dist_btw_webs)/2; mat_thick, total_height - top_t - y_bar];
end


%iteration functions --> iterate through possible geometries of each design and return the best of each one. 

function [best] = iterate_d0(V, B)
    global area_mat L area_reinforcemnets dist_btw_webs mat_thick
    fos_max = 0;
    best = dictionary;
    for num_diaphragams = 5:1:7
        for top_layers = 1:2
            for top_width = 100:1:200
                for total_height = 20:20:180
                    for glue_tab_width = 4:1:20
                        [y_bar, I, Q, area_cs, cases] = geom_d0(top_layers, top_width, total_height, glue_tab_width);
                        area_used = area_cs/mat_thick * L + num_diaphragams * top_width * total_height + area_reinforcemnets;
                        %glue joints = list of joints [b, Q]
                        glue_joints = [2 * glue_tab_width, (top_width * top_layers * mat_thick) * (total_height - y_bar - top_layers * mat_thick/2)];
                        if area_used > area_mat
                            continue
                        end
                        keys = ["type", "y_bar", "I", "Q", "cross_sectional_area", "num_diaphragams", "top_width", ...
                            "bottom_width", "total_height", "web_height", "glue joints", ...
                            "cases", "area_used"];
                        vals = {"d0", y_bar, I, Q, area_cs, num_diaphragams, top_width, ...
                            dist_btw_webs, total_height, total_height - (top_layers + 1) * mat_thick, ...
                            glue_joints, cases, area_used};
                        design_info = dictionary(keys, vals);
                        [fos, mode, fos_values] = find_fos_with_v_b(max(V), max(B), design_info);
                        if fos >= fos_max
                            fos_max = fos;
                            design_info("fos") = {fos};
                            design_info("way it fails") = {mode};
                            design_info("fos_values") = {fos_values};
                            best = design_info;
                        end
                    end
                end
            end
        end
    end
    %once we have the best design, represent it graphically
    rep_fos(V, B, best)
    hold on
    title("Max Min FOS of Design 0 Box Girder Along Bridge")
    xlabel("Position along bridge [mm]")
    ylabel("Minimum factor of safety [-]")
    legend("Design 0");
end

function [best] = iterate_ibeam(V, B)
    global area_mat L area_reinforcemnets mat_thick
    fos_max = 0;
    best = dictionary;
    for web_layers = 1:2
        for num_diaphragams = 5:1:7
            for top_layers = 1:2
                for top_width = 100:5:200
                    for total_height = 20:20:180
                        for glue_tab_width = 4:2:20
                            for btm_width = 40:10:100
                                [y_bar, I, Q, area_cs, cases] = geom_ibeam(top_layers, top_width, total_height, glue_tab_width, btm_width, web_layers);
                                area_used = area_cs/mat_thick * L + num_diaphragams * top_width * total_height + area_reinforcemnets;
                                if area_used > area_mat
                                    continue
                                end
                                top_t = top_layers * mat_thick;
                                %glue joints = list of joints [b, Q]: top tabs under the deck, bottom tabs on the bottom flange
                                glue_joints = [2 * glue_tab_width, (top_width * top_t) * (total_height - y_bar - top_t/2); ...
                                    2 * glue_tab_width, (btm_width * mat_thick) * (y_bar - mat_thick/2)];
                                keys = ["type", "y_bar", "I", "Q", "area", "num_diaphragams", "top_width", ...
                                    "bottom_width", "total_height", "web_height", "web_width", ...
                                    "glue joints", "cases", "area_used"];
                                vals = {"ibeam", y_bar, I, Q, area_cs, num_diaphragams, top_width, ...
                                    btm_width, total_height, total_height - (top_layers + 1) * mat_thick, ...
                                    web_layers * mat_thick, ...
                                    glue_joints, cases, area_used};
                                design_info = dictionary(keys, vals);
                                [fos, mode, fos_values] = find_fos_with_v_b(max(V), max(B), design_info);
                                if fos >= fos_max
                                    fos_max = fos;
                                    design_info("fos") = {fos};
                                    design_info("way it fails") = {mode};
                                    design_info("fos_values") = {fos_values};
                                    best = design_info;
                                end
                            end
                        end
                    end
                end
            end
        end
    end
    %once we have the best design, represent it graphically
    rep_fos(V, B, best)
    hold on
    title("Max Min FOS of I Beam Along Bridge")
    xlabel("Position along bridge [mm]")
    ylabel("Minimum factor of safety [-]")
    legend("I beam");
end


function [best] = iterate_pi(V, B)
    global area_mat L area_reinforcemnets dist_btw_webs mat_thick
    support_len = 60; %bottom plate over each support (the handout needs a 60 mm flat bottom at both ends)
    fos_max = 0;
    best = dictionary;
    for num_diaphragams = 5:1:7
        for top_layers = 1:2
            for top_width = 100:1:200
                for total_height = 20:20:180
                    for glue_tab_width = 4:1:20
                        [y_bar, I, Q, area_cs, cases] = geom_pi(top_layers, top_width, total_height, glue_tab_width);
                        area_used = area_cs/mat_thick * L + 2 * (dist_btw_webs + mat_thick) * support_len ...
                            + num_diaphragams * top_width * total_height + area_reinforcemnets;
                        %glue joints = list of joints [b, Q]
                        glue_joints = [2 * glue_tab_width, (top_width * top_layers * mat_thick) * (total_height - y_bar - top_layers * mat_thick/2)];
                        if area_used > area_mat
                            continue
                        end
                        keys = ["type", "y_bar", "I", "Q", "area", "num_diaphragams", "top_width", ...
                            "bottom_width", "total_height", "web_height", "glue joints", ...
                            "cases", "area_used"];
                        vals = {"pi", y_bar, I, Q, area_cs, num_diaphragams, top_width, ...
                            dist_btw_webs, total_height, total_height - top_layers * mat_thick, ...
                            glue_joints, cases, area_used};
                        design_info = dictionary(keys, vals);
                        [fos, mode, fos_values] = find_fos_with_v_b(max(V), max(B), design_info);
                        if fos >= fos_max
                            fos_max = fos;
                            design_info("fos minimum") = {fos};
                            design_info("way it fails") = {mode};
                            design_info("fos_values") = {fos_values};
                            best = design_info;
                        end
                    end
                end
            end
        end
    end

    %once we have the best design, represent it graphically
    rep_fos(V, B, best)
    hold on
    title("Max Min FOS of Pi Beam Along Bridge")
    xlabel("Position along bridge [mm]")
    ylabel("Minimum factor of safety [-]")
    legend("pi beam");
end

%function to find the factor of safety using a given shear and bending force. Calculates the fos due to different kinds of failiures
%at different points along the bridge, and returns each fos along with the minimum and the mode of failiure. Only one --> all 
%values specific to specific designs have already been calculated in the previous functions

function[fos_min, mode, fos_values] = find_fos_with_v_b(v_max, b_max, design)
    global L mat_thick
    matboard = dictionary( ...
        ["tensile", "compressive", "s_max", "shear_strength", "E", "mew"], ...
        [30, 6, 6, 4, 4000, 0.2]);
    cement = dictionary("shear_strength", 2);
    %compression force = (My/I)
    comp_stress = b_max * (design{"total_height"} - design{"y_bar"}) / design{"I"};
    %tension stress
    ten_stress = b_max * design{"y_bar"} / design{"I"};
    %shear force of entire cross section
    web_width = mat_thick;
    if isKey(design, "web_width")
        web_width = design{"web_width"};
    end
    shear_cs = design{"Q"} * v_max / (design{"I"} * 2 * web_width);
    %shear force of glue
    shears_glues = [];
    joints = design{"glue joints"};
    for i = joints'
        shears_glues(end+1) = i(2) * v_max / (design{"I"} * i(1));
    end
    shear_glue = max(shears_glues);
    %buckling cases
    case_ks = [4, 0.425, 6];
    bucklings_cases = [];
    design_ts_and_bs = design{"cases"};
    for i = 1:3;
        t = design_ts_and_bs(i, 1);
        b = design_ts_and_bs(i,2);
        if isnan(t), continue; end
        bucklings_cases(end+1) = (case_ks(i) * pi^2 * matboard("E")/(12 * (1 - matboard("mew")^2))) * (t/b)^2;
    end
    %buckling case 4
    %diaphragams will be placed at each support and at ends, then there
    %will be 1-3 more which will be evenly spaced out through the length of
    %the bridge. there may also be less, so do safety check
    if design{"num_diaphragams"} > 3
        max_dist_diaphragams = 1200/(design{"num_diaphragams"}-3);
        buckling_4 = (5 * pi^2 * matboard("E"))/(12 * (1-matboard("mew")^2)) * ((web_width/design{"web_height"} )^2 + (web_width/max_dist_diaphragams)^2);
    else
        buckling_4 = (5 * pi^2 * matboard("E"))/(12 * (1-matboard("mew")^2)) * ((web_width/design{"web_height"} )^2);
    end
    fos_values = dictionary(...
        ["tension", "compression", "shear", "glue shear", "plate buckling", "shear buckling"], ...
        [matboard("tensile") / ten_stress, ...
        matboard("compressive") / comp_stress, ...
        matboard("shear_strength") / shear_cs, ...
        cement("shear_strength") / shear_glue, ...
        min(bucklings_cases) / comp_stress, ...
        buckling_4 / shear_cs]);
    [fos_min, i] = min(abs(values(fos_values)));
    mode = keys(fos_values);
    mode = mode(i);
end

%graphical representation of fos for specific designs. Runs through every point on the bridge and calculates fos
%at that point, then plots it. 

function  [] =  rep_fos(v_env, b_env, design)
    global L
    foses =  0:1:L-1;
    for  pos =  1:1:L
        foses(pos) = find_fos_with_v_b(v_env(pos), b_env(pos), design);
    end
    plot(0:1:L-1,  foses,  "r")
end


%get shear envelopes
[x, V_1, M_1] = envelope(loads_case_1);
[x, V_2, M_2] = envelope(loads_case_2);

%plot shear envelopes for load case 1
figure(1)
tiledlayout(2,1)
nexttile
plot(x, V_1, "r")
title("Load Case 1 - Shear Force Envelope")
xlabel("Position along bridge [mm]")
ylabel("Shear force [N]")

legend("MAX SHEAR FOR LOAD CASE 1");
xlim([0,L])
hold off
nexttile
plot(x, M_1, "g")
title("Load Case 1 - Bending Moment Envelope")
xlabel("Position along bridge [mm]")
ylabel("Bending moment [N mm]")
legend("MAX BENDING MOMENT FOR LOAD CASE 1");
xlim([0,L])

%plot shear envelopes for load case 2
figure(2)
tiledlayout(2,1)
nexttile
plot(x, V_2, "r")
legend("MAX SHEAR FOR LOAD CASE 2");
title("Load Case 2 - Shear Force Envelope")
xlabel("Position along bridge [mm]")
ylabel("Shear force [N]")
xlim([0,L])
hold off
nexttile
plot(x, M_2, "g")
title("Load Case 2 - Bending Moment Envelope")
xlabel("Position along bridge [mm]")
ylabel("Bending moment [N mm]")
legend("MAX BENDING MOMENT FOR LOAD CASE 2");
xlim([0,L])

%testing design 0 calculations
disp("testing design 0 from handout")
top_layers = 1;
top_width = 100;
total_height = 76.27;
glue_tab_width = 5;


[y_bar, I, Q, area, cases] = geom_d0(top_layers, top_width, total_height, glue_tab_width)
glue_joints = [2 * glue_tab_width, (top_width * top_layers * mat_thick) * (total_height - y_bar - top_layers * mat_thick/2)];
keys = ["type", "y_bar", "I", "Q", "cross_sectional_area", "num_diaphragams", "top_width", ...
    "bottom_width", "total_height", "web_height", "glue joints", ...
    "cases", "area_used"];
vals = {"d0", y_bar, I, Q, area, 0, top_width, ...
    dist_btw_webs, total_height, total_height - (top_layers + 1) * mat_thick, ...
    glue_joints, cases, "n/a"};
design_info = dictionary(keys, vals);
[fos_min, mode, fos_values] = find_fos_with_v_b(max(V_1), max(M_1), design_info)


%finding best designs
disp("best of each design")
figure(3)
tiledlayout(3, 1)
nexttile
best_d0 = iterate_d0(V_2,M_2)
disp("fos values")
disp(best_d0{"fos_values"})
nexttile
best_I_beam = iterate_ibeam(V_2,M_2)
disp("glue joints")
disp(best_I_beam{"glue joints"})
disp("fos values")
disp(best_I_beam{"fos_values"})
nexttile
best_pi_beam = iterate_pi(V_2,M_2)
disp("fos values")
disp(best_pi_beam{"fos_values"})

%Comparing to Original Design 0 Cross-Section From Deliverable 1
% ORIGINAL DESIGN 0 properties from Deliverable 1
I = 418000;       
y_bar = 41.4;     

total_height = 76.27;
web_height = 73.73;

% Calculated from the same geometry using y_bar = 41.4.

Q = 6200.2797;        
Qglue = 4347.845;     
% Plate buckling dimensions: [thickness, unsupported width]
cases = [1.27, 77.46; ...  
    1.27, 10; ...     
    1.27, 33.6];      

% Store the fixed original design
original_d0 = dictionary( ...
    ["type", "y_bar", "I", "Q", "total_height", ...
    "web_height", "glue joints", "cases", ...
    "num_diaphragams", "diaphragm_spacing"], ...
    {"d0", y_bar, I, Q, total_height, ...
    web_height, [10, Qglue], cases, 4, 400});

% Overall FOS using the moving Load Case 1 envelopes
[fos_min, mode, fos_values] = find_fos_with_v_b( ...
    max(abs(V_1)), max(M_1), original_d0);

figure(4)
rep_fos(V_1, M_1, original_d0)
title("Max Min FOS of Original Design 0 Beam Along Bridge")
xlabel("Position along bridge [mm]")
ylabel("Minimum factor of safety [-]")
legend("Original Design 0 ");
disp(fos_values)
disp(fos_min)
disp(mode)
