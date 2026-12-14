function G = addEdgeDistances(G, latVarName, lonVarName, distVarName)
%ADDEDGEDISTANCES  Haversine length in km of every edge of a graph.
%
%   G = ADDEDGEDISTANCES(G) adds the edge variable havdist_km to the graph
%   or digraph G: the great-circle distance between the two end nodes of
%   every edge, in km, by the haversine formula on a sphere of radius
%   6,371.0088 km (the mean Earth radius). The coordinates are read from
%   the node variables lat and lon, in degrees. An edge variable of that
%   name is overwritten.
%
%   G = ADDEDGEDISTANCES(G, latVarName, lonVarName, distVarName) reads the
%   coordinates from the node variables latVarName and lonVarName and
%   writes the distances to the edge variable distVarName. Only the call
%   with G alone takes the default names: a call with two or three inputs
%   stops with MATLAB's error "Not enough input arguments".
%
%   loadNetwork.m calls ADDEDGEDISTANCES(G, "lat", "lon", "Weight") and
%   rescales the weights to [1, 2]: the edge costs of Rev1's loader
%   (initBosWashGraph.m), kept as net.Ghav.
%
% INPUT
%   G            graph or digraph; its node table holds the latitude and
%                longitude of every node, in degrees
%   latVarName   node variable of the latitudes ("lat" in the one-input call)
%   lonVarName   node variable of the longitudes ("lon")
%   distVarName  edge variable to write ("havdist_km")
%
% OUTPUT
%   G            the input graph with the edge variable distVarName:
%                |E|-by-1 double, km
%
% See also LOADNETWORK, DEG2RAD, FINDNODE.

% --- 1. Default variable names (the call with G alone) ----------------------
if nargin == 1
    latVarName = "lat";
    lonVarName = "lon";
    distVarName = "havdist_km";
end

% --- 2. End nodes of every edge as node indices ----------------------------
% EndNodes holds node indices for a graph without node names, and the names
% (a cell array) otherwise; findnode turns names into indices.
E = G.Edges.EndNodes; % |E|-by-2: node indices or node names

if isnumeric(E) % already indices
    s = E(:,1);
    t = E(:,2);
else % cellstr/string
    s = findnode(G, E(:,1));
    t = findnode(G, E(:,2));
end

% --- 3. Haversine distance between the end nodes ---------------------------
R      = 6371.0088; % mean Earth radius, kilometers
latRad = deg2rad(G.Nodes.(latVarName)(:)); % m x 1, in radians
lonRad = deg2rad(G.Nodes.(lonVarName)(:));

lat1 = latRad(s);
lat2 = latRad(t);
lon1 = lonRad(s);
lon2 = lonRad(t);

dLat = lat2 - lat1;
dLon = lon2 - lon1;

% a = sin^2(dLat/2) + cos(lat1) cos(lat2) sin^2(dLon/2); the central angle
% between the end nodes is c = 2 atan2(sqrt(a), sqrt(1 - a)), the distance R c.
a = sin(dLat/2).^2 + cos(lat1).*cos(lat2).*sin(dLon/2).^2;
c = 2 .* atan2(sqrt(a), sqrt(1-a));

G.Edges.(distVarName) = R * c; % |E| x 1 numeric column (km)

end