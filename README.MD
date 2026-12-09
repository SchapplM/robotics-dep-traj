# Trajectory toolbox

This repository contains a collection of Matlab functions on trajectories.

Moritz Schappler, schappler@imes.uni-hannover.de, 2018-03  
(C) Institute of Mechatronic Systems, University of Hannover

## Usage

To use this repository, the path has to be initialized with the script `trajectory_toolbox_path_init.m` from the root folder.

### Dependencies

Some functions need the repository robotics-dep-ext ([GitHub](https://github.com/SchapplM/robotics-dep-ext), [LUH internal](https://gitlab.projekt.uni-hannover.de/imes-material/matlab-ext)) with external functions and toolboxes.

### Unit tests

The individual functions of the repository can be run through the unit tests in the folder `examples_tests`. The correct functioning of the whole repository can be checked with the overall test script `trajectory_toolbox_test_repo.m` from the root folder.

## Contents

This section gives a short overview of the functions in this repository. How they work is explained in the respective function files and unit tests.

* Trapezoidal profiles of arbitrary continuous differentiability: `traj_trapezN.m`, `traj_trapezN_single.m`
* Polynomial profiles of arbitrary continuous differentiability based on Bernstein polynomials: `traj_polynomN_single.m`
* Cone trajectory in the workspace: `traj_rot_cone_angaxis.m`

## Extension

Further general functions should be added following the naming scheme and basic programming conventions, and thereby be made available to all members of the institute.
