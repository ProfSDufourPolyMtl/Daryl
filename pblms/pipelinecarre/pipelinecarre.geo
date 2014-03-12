Point(1) = {5.0,-2.0,0.0,0.10};
Point(2) = {5.0,-1.0,0.0,0.10};
Point(3) = {5.0,-1.0,0.5,0.10};
Point(4) = {5.0,-1.0,1.0,0.10};
Point(5) = {5.0,-2.0,1.0,0.10};
Point(6) = {5.0,-2.0,0.5,0.10};

Line(1)  = {1,2};
Line(2)  = {2,3};
Line(3)  = {3,4};
Line(4)  = {4,5};
Line(5)  = {5,6};
Line(6)  = {6,1};
Line(7)  = {6,3};

Line Loop(1) = {1,2,-7,6};
Line Loop(2) = {3,4,5,7};

Plane Surface(1) = {1};
Plane Surface(2) = {2};

Extrude {-5,0,0} {
  Surface{1};
  Surface{2};
}
Extrude {{0,0,1},{0,0,0},-Pi/2.0} {
  Surface{29};
  Surface{51};
}
Extrude {0,5,0} {
  Surface{73};
  Surface{95};
}