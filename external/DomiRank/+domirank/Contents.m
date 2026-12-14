% DomiRank Centrality package
%
% MATLAB translation of the Python package mengsig/DomiRank by Marcus
% Engsig, which accompanies Engsig et al. (2024), Nature Communications
% 15:56. See README.md, NOTICE.md and NEC_CHANGES.md in the folder that
% holds +domirank.
%
% Core computation
%   domirank                  - Analytical or iterative DomiRank scores.
%   find_eigenvalue           - Minimum adjacency eigenvalue / legacy bound.
%   optimal_sigma             - Grid search for attack-optimal competition.
%
% Attack and network utilities
%   generate_attack           - Descending centrality attack order.
%   network_attack_sampled    - Sampled LCC and link-mass deterioration.
%   get_component_size        - Largest connected-component size.
%   get_largest_component     - Largest connected induced subgraph.
%   get_link_size             - Sum of adjacency entries.
%   remove_node               - Remove graph nodes or zero matrix rows/cols.
%   relabel_nodes             - One-based MATLAB node mapping.
%   to_adjacency              - Validated sparse adjacency conversion.
