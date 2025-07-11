// ----------- BEGIN INPUT ------------

N = 3; //p+1 (if DG)
nl = 32; // Baseline
nlz = 3; // Baseline
ny = 3.; //Coarse

r = 1.001^(N/2); // Coarse
scale = 1.0;

// ----------- END INPUT --------------


lx=1.0*scale; 
lz=0.25*scale; 
lc = lx/nl;


Point(1) = {0, 0, 0, lc};
line[] = Extrude {lx, 0, 0.} {
  Point{1}; Layers{Round(nl)};
};


surface[] = Extrude {0, 0, lz} {
  Line{line[1]}; Layers{nlz}; Recombine;
};

ly = 0.25*scale;
volume[] = Extrude {0.0,ly,0.0} {
  Surface{surface[1]}; Layers{ ny }; Recombine;
};


// Real entities
Physical Surface ("wall") = {5,27};
Physical Surface("Periodic") = {26,18,22,14,5,27};
Physical Volume  ("fluid") = {volume[1]};

Mesh.MshFileVersion = 2.2;

Mesh.ElementOrder = 4;

Mesh 3;

Periodic Surface {18} = {26} Translate {lx, 0, 0};
Periodic Surface {22} = {14} Translate {0, 0, lz};
Periodic Surface {27} = {5} Translate {0, ly, 0};
