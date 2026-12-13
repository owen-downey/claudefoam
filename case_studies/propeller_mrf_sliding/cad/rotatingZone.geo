SetFactory("OpenCASCADE");
Cylinder(1) = {-0.12, 0, 0, 0.24, 0, 0, 0.24};
Dilate {{0, 0, 0}, 1000} { Volume{1}; }
Save "rotatingZone.step";
