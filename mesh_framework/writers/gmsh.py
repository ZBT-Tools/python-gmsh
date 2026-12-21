"""Gmsh writers for labeled volume meshes."""

from pathlib import Path

from ..mesh import ElementOrdering, Mesh


def _element_groups(mesh: Mesh):
    for tag, region in enumerate(mesh.regions, 1):
        yield 3, tag, region.name, region.hexes
    for tag, boundary in enumerate(mesh.boundaries, 1):
        yield 2, tag, boundary.physical_name, boundary.quads


def _node_tags(mesh: Mesh):
    used = {node for _, _, _, elements in _element_groups(mesh) for element in elements for node in element}
    return {node: tag for tag, node in enumerate(sorted(used), 1)}


def _connectivity(elements, node_tags, permutation):
    for element in elements:
        yield [node_tags[element[index]] for index in permutation]


def populate_model(gmsh, mesh: Mesh, *, model_name: str, msh_version: float = 2.2,
                   ordering: ElementOrdering = ElementOrdering()) -> None:
    mesh.validate()
    node_tags = _node_tags(mesh)
    gmsh.model.add(model_name)
    gmsh.option.setNumber("Mesh.MshFileVersion", msh_version)
    gmsh.option.setNumber("Mesh.Binary", 0)
    for tag, _ in enumerate(mesh.boundaries, 1):
        gmsh.model.addDiscreteEntity(2, tag)
    for tag, region in enumerate(mesh.regions, 1):
        surfaces = [index for index, group in enumerate(mesh.boundaries, 1) if region.key in group.region_keys]
        gmsh.model.addDiscreteEntity(3, tag, surfaces)
    coordinates = [value for node in node_tags for value in mesh.nodes[node]]
    gmsh.model.mesh.addNodes(3, 1, list(node_tags.values()), coordinates)

    next_tag = 1
    for dim, tag, _, elements in _element_groups(mesh):
        if elements:
            permutation = ordering.hexes if dim == 3 else ordering.quads
            connectivity = [node for element in _connectivity(elements, node_tags, permutation) for node in element]
            tags = list(range(next_tag, next_tag + len(elements)))
            gmsh.model.mesh.addElements(dim, tag, [5 if dim == 3 else 3], [tags], [connectivity])
            next_tag += len(elements)
    gmsh.model.mesh.reclassifyNodes()
    for dim, tag, name, _ in _element_groups(mesh):
        entity_name = mesh.boundaries[tag - 1].entity_name if dim == 2 else name
        gmsh.model.setEntityName(dim, tag, entity_name)
        if name is not None:
            physical = gmsh.model.addPhysicalGroup(dim, [tag])
            gmsh.model.setPhysicalName(dim, physical, name)


def write_msh(mesh: Mesh, outfile: str | Path, *, msh_version: float = 2.2,
              ordering: ElementOrdering = ElementOrdering(), model_name: str | None = None) -> None:
    import gmsh

    outpath = Path(outfile)
    outpath.parent.mkdir(parents=True, exist_ok=True)
    gmsh.initialize()
    try:
        populate_model(gmsh, mesh, model_name=model_name or outpath.stem, msh_version=msh_version, ordering=ordering)
        gmsh.write(str(outpath))
    finally:
        gmsh.finalize()


def write_intermediate(mesh: Mesh, outfile: Path, *, ordering: ElementOrdering = ElementOrdering(),
                       save_all: bool = False) -> None:
    mesh.validate()
    groups = [group for group in _element_groups(mesh) if group[2] is not None or save_all]
    physical = {(dim, tag): index for index, (dim, tag, _, _) in enumerate(
        (group for group in groups if group[2] is not None), 1
    )}
    node_tags = _node_tags(mesh)
    with outfile.open("w", encoding="ascii", newline="\n") as stream:
        stream.write(f"$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n{len(physical)}\n")
        for dim, tag, name, _ in groups:
            if name is not None:
                stream.write(f'{dim} {physical[dim, tag]} "{name}"\n')
        stream.write(f"$EndPhysicalNames\n$Nodes\n{len(node_tags)}\n")
        for node, tag in node_tags.items():
            x, y, z = mesh.nodes[node]
            stream.write(f"{tag} {x:.17g} {y:.17g} {z:.17g}\n")
        stream.write(f"$EndNodes\n$Elements\n{sum(len(elements) for _, _, _, elements in groups)}\n")
        element_tag = 1
        for dim, tag, _, elements in groups:
            element_type = 5 if dim == 3 else 3
            physical_tag = physical.get((dim, tag), 0)
            permutation = ordering.hexes if dim == 3 else ordering.quads
            for nodes in _connectivity(elements, node_tags, permutation):
                connectivity = " ".join(map(str, nodes))
                stream.write(f"{element_tag} {element_type} 2 {physical_tag} {tag} {connectivity}\n")
                element_tag += 1
        stream.write("$EndElements\n")
