Point(1)  = {5.0,-1.5, 0.0,0.1};
Point(2)  = {5.0,-1.0, 0.0,0.1};
Point(3)  = {5.0,-1.5, 0.5,0.1};
Point(4)  = {5.0,-2.0, 0.0,0.1};
Point(5)  = {5.0,-1.5,-0.5,0.1};

Circle(1) = {3, 1, 2};
Circle(2) = {4, 1, 3};
Line(3) = {4, 1};
Line(4) = {1, 2};
Circle(5) = {5, 1, 4};
Circle(6) = {2, 1, 5};

Line Loop(7) = {3, 4, -1, -2};
Ruled Surface(8) = {7};
Line Loop(9) = {6, 5, 3, 4};
Ruled Surface(10) = {9};

Extrude {-5,0,0} {
  Surface{8};
  Surface{10};
}
Extrude {{0,0,1},{0,0,0},-Pi/2.0} {
  Surface{32};
  Surface{54};
}
Extrude {0,5,0} {
  Surface{76};
  Surface{98};
}