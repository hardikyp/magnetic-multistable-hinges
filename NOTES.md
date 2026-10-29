# Simulation parameters

## Torsional hinge parameters corresponding to 24 magnet hub  

``` matlab

% Coordinates & structures
coords = [0, 0;
          0.0942*cosd(15), 0.0942*sind(15);
          2*0.0942*cosd(15), 0];
L = 0.0942;
theta = 15;

% Loading
force = [1000, 0;
         0, 0;
         0, 0];

% Spring parameters
alpha1 = 30;
alpha2 = 360 - alpha1;
delta = 15;
nPeaks = 4; % (for when rest angle is 210)
epsSmooth = 5;
kT = 6;

% Solver settings
iter = 60000;
arcLength = 0.00002;

```


## Torsional hinge parameters corresponding to 40 magnet hub  

``` matlab

% Coordinates & structures
coords = [0, 0;
          0.0942*cosd(9), 0.0942*sind(9);
          2*0.0942*cosd(9), 0];
L = 0.0942;
theta = 9;

% Loading
force = [1000, 0;
         0, 0;
         0, 0];

% Spring parameters
alpha1 = 18;
alpha2 = 360 - alpha1;
delta = 9;
nPeaks = 8; % (for when rest angle is 198)
epsSmooth = 3;
kT = 2.5;

% Solver settings
iter = 150000;
arcLength = 0.00001;

```