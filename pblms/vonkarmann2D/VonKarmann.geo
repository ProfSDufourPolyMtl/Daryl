Point (1) = {-0.5, 0, -0.5, 0.05};
Point (2) = {0, -0.5, -0.5, 0.05};
Point (3) = {0.5, 0, -0.5, 0.05};
Point (4) = {0, 0.5, -0.5, 0.05};
Point (5) = {0, 0, -0.5, 0.05};
Point (6) = {-4.5, -4.5, -0.5, 0.25};
Point (7) = {15.5, -4.5, -0.5, 0.25};
Point (8) = {15.5, 4.5, -0.5, 0.25};
Point (9) = {-4.5, 4.5, -0.5, 0.25};
Circle(1) = {3, 5, 4};
Circle(2) = {4, 5, 1};
Circle(3) = {1, 5, 2};
Circle(4) = {2, 5, 3};
Line(5) = {9, 6};
Line(6) = {6, 7};
Line(7) = {7, 8};
Line(8) = {8, 9};
Line Loop(9) = {8, 5, 6, 7};
Line Loop(10) = {1, 2, 3, 4};
Plane Surface(11) = {9, 10};
Extrude {0, 0, 1} {
  Surface{11};
}
Physical Surface(54) = {53, 11};
Physical Surface(55) = {24, 32};
Physical Surface(56) = {52, 48, 40, 44};
Physical Surface(57) = {36};
Physical Surface(58) = {28};
