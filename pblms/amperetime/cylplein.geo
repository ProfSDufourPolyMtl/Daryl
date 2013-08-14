cl1 = 0.00015;
cl2 = 0.00075;
r1  = 0.002;
r2  = 0.008;
h   = 0.002;
Point(1) = {0, 0, 0, cl1};
Point(2) = {r1, 0, 0, cl1};
Point(3) = {r2, 0, 0, cl2};
Point(4) = {-r2, 0, 0, cl2};
Point(5) = {-r1, 0, 0, cl1};
Point(6) = {0, r1, 0, cl1};
Point(7) = {0, -r1, 0, cl1};
Point(8) = {0, -r2, 0, cl2};
Point(9) = {0, r2, 0, cl2};
Circle(1) = {6, 1, 2};
Circle(2) = {2, 1, 7};
Circle(3) = {7, 1, 5};
Circle(4) = {5, 1, 6};
Circle(5) = {3, 1, 8};
Circle(6) = {8, 1, 4};
Circle(7) = {4, 1, 9};
Circle(8) = {9, 1, 3};
Line Loop(9) = {8, 5, 6, 7};
Line Loop(10) = {1, 2, 3, 4};
Plane Surface(11) = {9, 10};
Plane Surface(12) = {10};
Extrude {0, 0, h} {
  Surface{11, 12};
}
