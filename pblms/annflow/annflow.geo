Point(1)  = {5.0,-1.50, 0.00,0.09};
Point(2)  = {5.0,-1.00, 0.00,0.09};
Point(3)  = {5.0,-1.50, 0.50,0.09};
Point(4)  = {5.0,-2.00, 0.00,0.09};
Point(5)  = {5.0,-1.50,-0.50,0.09};
Point(6)  = {5.0,-1.25, 0.00,0.09};
Point(7)  = {5.0,-1.50, 0.25,0.09};
Point(8)  = {5.0,-1.75, 0.00,0.09};
Point(9)  = {5.0,-1.50,-0.25,0.09};

Circle(1) = {6, 1, 9};
Circle(2) = {2, 1, 5};
Circle(3) = {7, 1, 6};
Circle(4) = {3, 1, 2};
Circle(5) = {8, 1, 7};
Circle(6) = {4, 1, 3};
Circle(7) = {9, 1, 8};
Circle(8) = {5, 1, 4};

Line(9) = {7, 3};
Line(10) = {8, 4};
Line(11) = {9, 5};
Line(12) = {6, 2};
Line Loop(13) = {9, -6, -10, 5};
Plane Surface(14) = {13};
Line Loop(15) = {10, -8, -11, 7};
Plane Surface(16) = {15};
Line Loop(17) = {11, -2, -12, 1};
Plane Surface(18) = {17};
Line Loop(19) = {12, -4, -9, 3};
Plane Surface(20) = {19};
Line Loop(21) = {5, 3, 1, 7};
Plane Surface(22) = {21};

Extrude {-5,0,0} {
  Surface{14};
  Surface{16};
  Surface{18};
  Surface{20};
  Surface{22};
}

Extrude {{0,0,1},{0,0,0},-Pi/2.0} {
  Surface{44};
  Surface{66};
  Surface{88};
  Surface{110};
  Surface{132};
}

Extrude {0,5,0} {
  Surface{154};
  Surface{176};
  Surface{198};
  Surface{220};
  Surface{242};
}
