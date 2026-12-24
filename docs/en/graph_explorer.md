# Graph exploration and Gephi features

**Restore full graph** clears community, component, identifier, degree, centrality, score, neighborhood and molecular-selection filters. It also disables aggregation and fits the camera. Switching between Full Graph and MCC performs the same cleanup. **Clear filters / return to network** retains the chosen universe while clearing its restrictions.

Networks above 3,000 nodes or 12,000 edges use a raster background and a vector layer for selection and neighbors. Every node has coordinates and remains clickable. The scene is at most 4,096 px per dimension; zoom, search and inspection remain available. The scene and image are updated before camera calls when returning from a subgraph. Coordinates missing from a layout for another universe are completed from the saved full layout.

## Exact or approximate search

By default, **Compute similarity** compares every fingerprint pair. **Approximate search (may omit relationships)** uses MinHash LSH to preselect candidates; RDKit similarity is still computed for those candidates. LSH approximates Jaccard, so it applies only to Tanimoto. Other metrics always use exact search. Approximate search can miss edges above the threshold. The explorer displays the method used and the exported JSON report records it. Leave this option off when a complete network at the chosen threshold is required.

## Components and chemical profiles

On the **Components** tab, select **Calculate component profile**. The paginated table shows identifier, compounds, edges, density, leading scaffold and support. Sort by column headers or search for `C12`, a compound code or scaffold SMILES. **Include isolated compounds** reveals nodes without edges. **Show in network** opens the group on the Network tab; **Component of the selected compound** locates the selected node's group. **Structures** draws the scaffolds and **MCS** finds the common substructure for up to 500 compounds, with a 10 s limit and cancellation.

The profile counts the most frequent Bemis–Murcko scaffold, without stereochemistry, using the largest fragment of mixtures. Support is the number of compounds with that scaffold divided by compounds with valid SMILES; acyclic compounds remain in the denominator. **Predominant** requires support above 50% and at least three compounds in the group. Ties list all leading scaffolds. Missing and invalid SMILES are counted separately. The profile describes structure, not biological activity.

**Show topology and diversity** adds **Bridges** (edges whose removal splits the group), **Articulations** (nodes holding it together) and **Diversity** (distinct scaffolds divided by compounds with valid SMILES). These data also appear in **Download component profile (CSV)** and **(JSON)**. Calculation runs on demand and is stored in the visualization cache without rewriting the scientific artifact. When largest components tie in size, a warning explains that component 1 was chosen by lowest identifier and that MCC follows this choice.

MCS is a substructure shared by the compounds; it is neither the most frequent scaffold nor a centroid. The historical `centroids` folder stores the MCC's MCS.

## Threshold sensitivity

**Threshold sensitivity** recounts edges, components, largest component and isolates at the run threshold and at +5, +10, +15 and +20 points, using an inclusive cutoff. Only thresholds at or above the original one can be queried: lower-scoring pairs were never stored. Rerun similarity to lower the threshold.

## Per-component CSV files and docking inputs

**Filter by graphs** produces independent molecular tables in `Molecules` for each analysis:

| File | Included compounds |
| --- | --- |
| `<analysis>__full_graph.csv` | Full graph, including isolated nodes, with each compound's component |

This table is the sole indexed component source: `graph_component` distinguishes groups, and the stage writes no CSV per component. The explorer filters it in memory and exports the requested subset. The saved visualization maps each component to its number and size in `component_index`.

Numbers belong to that analysis's visualization. Each CSV retains `molecule_chembl_id`, `canonical_smiles` and other molecular properties and adds `degree`, `graph_analysis_id`, `graph_component`, `graph_is_mcc` and `graph_scope`. `compound_exports` maps each saved subset to its file. Analyses from different inputs remain separate.

Files also appear in **Files from this analysis**. In Vina, DOCK6 or GNINA settings, connect the graph output to the compound input and select files in the picker. Labels distinguish **Full graph**, **MCC / LCC · Component 1** and **Component N**, preserving analysis, origin and path. You may select one or several subsets; saved selections retain file identity when a pipeline is reopened.

### Send a component to another block

To use a component for docking or ADMET, write `component:N` in **Scientific entities** on the destination input, where `N` is the number on **Components**. The filter reads `graph_component` from the full graph, selected automatically when the source is automatic. The union of MCCs (`molecules.csv`) lacks components and is rejected with an explanation. Each component gets its own cache input, so blocks using different components do not share a normalized table. The older `community:N` filter remains valid and reads the same column.

When largest components tie, **Components** warns that component 1 was chosen by lowest identifier and MCC follows it. Select the desired component explicitly in this case.

Edge tables (`source,target,value`) remain in results but are not molecular outputs. A graph built only from external edges needs a companion compound table with SMILES before its subsets can feed docking.

Older `<analysis>.csv` and `molecules.csv` files remain for compatibility. The first holds that analysis's MCC; the second is a union of MCCs, not the full graph. Labels make this explicit. Rerun the graph block to obtain new subsets for old projects; saved results are not rewritten retroactively.

## Available features

Features were compared with the [official Gephi guide](https://gephi.org/quickstart/) and [layout catalog](https://docs.gephi.org/desktop/Plugins/Layout/).

| Feature | BioMolExplorer |
| --- | --- |
| Overview and navigation | Full, MCC, components, communities, 1–3 step ego network, search, zoom, fit, expanded view and 2D/3D inspection |
| ForceAtlas2 | Deterministic CPU implementation, linear or LinLog attraction, degree + 1 masses, gravity and adaptive speed; exact repulsion; 80 iterations |
| Fruchterman–Reingold | Networks up to 1,500 nodes / 20,000 edges, or per-component calculation and packing |
| Other layouts | Circular/rings, degree concentric, seeded Random (42), Kamada–Kawai, exploratory BFS and Louvain groups |
| Appearance and ranking | Color by metric or degree; size by metric or uniform; Viridis, green–yellow and blue–red |
| Appearance and partitions | Color by community, component or origin; IDs and counts in the paginated legend |
| Preview | Codes, edges and component outlines; selected nodes highlight neighbors |
| Filters | Identifier, component, community, degree range, centrality including k-core, score, ego and molecular properties |
| Statistics and ranking | Degree, degree centrality, betweenness, closeness, eigenvector, PageRank, k-core, clustering and triangles |
| Global statistics | Density, components, isolates, mean degree, mean clustering, modularity, assortativity, LCC diameter and mean path |
| Data Laboratory | Node and edge tables, search, ordering, 50 rows per page, compound inspection and full CSV of the searched selection |
| Export | CSV, JSON report, SVG and PNG with legend; GEXF and GraphML with properties and calculated metrics |
| Communities | Unweighted Louvain, resolution 1, seed 42; aggregation retains all groups and opens compounds on click |

ForceAtlas2 follows the force laws described by [Jacomy et al. (2014)](https://doi.org/10.1371/journal.pone.0098679). This implementation has finite execution and does not use Gephi's interactive engine or Barnes–Hut acceleration. Force layouts work per component up to 1,500 nodes / 20,000 edges, with a total budget of eight million pairs per iteration. Larger components use rings and display a warning. No compounds are sampled or omitted. Positions need not match Gephi.

Centrality calculations honor the limits shown in the panel and ranking help. Louvain permits up to 100,000 nodes / 500,000 edges, including Alzheimer experiment networks that exceeded the earlier limit. Per-node triangles and clustering estimate counting cost first and run only up to 20 million; above that, select a component or community. Mean clustering in global statistics requires at most 5,000 nodes and 20,000 edges. Diameter and mean path explicitly describe the LCC, up to 1,500 nodes / 20,000 edges. Unavailable metrics appear as `—` in gray.

## Interpret colors and export

The continuous bar shows zero, midpoint and maximum for the metric in the universe before filters, retaining comparison across communities. In green–yellow, green means low and yellow high. In Viridis, low values are purple. Size and color have independent selectors. A blue outline marks MCC membership. Partition colors are categories, not a ranking; repeated colors are disambiguated by IDs. For more than 90 categories, exports show the first 90 while the UI paginates and full data remain in reports.

SVG and PNG export the complete drawn network even when interaction uses a raster background. GEXF and GraphML export the filtered molecular subgraph, preserve score as an attribute and do not convert it to a topological distance or weight. GEXF includes position, color and size in [Gephi's visualization format](https://docs.gephi.org/desktop/User_Manual/Import/GEXF_File_Format/). GraphML includes the same data as attributes; importing software may require selecting those attributes for appearance. To export compounds from an aggregation, open the individual representation first.

Features needing absent data or engines are not simulated: timelines require temporal observations; geographic layouts require coordinates; OpenOrd/Yifan Hu, destructive graph editing, Java plugins and `.gephi` projects remain in Gephi. GEXF permits continuing the investigation there.
