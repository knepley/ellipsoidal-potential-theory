function [newtri,areas,centroids,normals] = pruneMesh(t,X,Y,Z)
thresholdArea = 1e-5;

[areas,centroids,normals]=checkMesh(t,X,Y,Z);
good= find(areas>thresholdArea);

newtri = t(good,:);
areas = areas(good);
centroids = centroids(good,:);
normals = normals(good,:);
