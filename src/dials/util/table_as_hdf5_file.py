from __future__ import annotations

import os
from typing import Dict, List, Optional

import h5py
import hdf5plugin
import numpy as np

from dxtbx import flumpy

import dials_array_family_flex_ext
from dials.array_family import flex


def compression() -> hdf5plugin.Bitshuffle:
    return hdf5plugin.Bitshuffle(cname="lz4")


def column_compression():
    """Compression for the per-reflection columns.

    exp48: none by default. Bitshuffle/LZ4 shrinks the float columns only
    ~1.6x but triples read and write time (h5py decodes small chunks on one
    thread). Set DIALS_REFL_COMPRESSION=bitshuffle for the previous files.
    """
    if os.environ.get("DIALS_REFL_COMPRESSION", "").lower() == "bitshuffle":
        return compression()
    return None


dials_to_nx_names = {
    "id": "id",
    "partial_id": "reflection_id",
    "entering": "entering",
    "flags": "flags",
    "panel": "det_module",
    "d": "d",
    "partiality": "partiality",
    "bbox": "bounding_box",
    "background.mean": "background.mean",
    "intensity.sum.value": "int_sum",
    "intensity.sum.variance": "int_sum_var",
    "intensity.prf.value": "int_prf",
    "intensity.prf.variance": "int_prf_var",
    "profile.correlation": "prf_cc",
    "lp": "lp",
    "num_pixels.background": "num_bg",
    "num_pixels.foreground": "num_fg",
    "num_pixels.background_used": "num_bg_used",
    "num_pixels.valid": "num_valid",
    "profile.rmsd": "prf_rmsd",
}

frame_sliced_shoebox_names = [
    "num_frames",
    "frames",
    "phi",
    "excitation_error",
    "partiality",
    "summation_intensity",
    "summation_intensity_variance",
    "summation_intensity_valid",
]

dials_to_nx_names_split = {
    "miller_index": ["h", "k", "l"],
    "xyzcal.px": ["predicted_px_x", "predicted_px_y", "predicted_frame"],
    "xyzcal.mm": ["predicted_x", "predicted_y", "predicted_phi"],
    "xyzobs.px.value": ["observed_px_x", "observed_px_y", "observed_frame"],
    "xyzobs.px.variance": [
        "observed_px_x_var",
        "observed_px_y_var",
        "observed_frame_var",
    ],
    "xyzobs.mm.value": ["observed_x", "observed_y", "observed_phi"],
    "xyzobs.mm.variance": ["observed_x_var", "observed_y_var", "observed_phi_var"],
}


def validate_format_return_groups(handle):
    """
    Validate that a h5 file contains the relevant spec to be successfully read
    For version 1, expected hierarchy /dials/{process name}/{data group id}/{data arrays}
    with each {data group id} having identifiers and experiment_ids as attributes plus data arrays
    i.e. multi-sweep data can be stored as separate groups.

    This function returns the groups (i.e. reflection tables), so that they can be iterated over and
    optionally combined into a single table in memory.
    """
    if (
        "file_type" not in handle.attrs
        or handle.attrs["file_type"] != "dials_processed_data"
        or "file_version" not in handle.attrs
    ):
        raise ValueError(
            "h5 file not recognised as DIALS processed data format (requires file_type attribute == dials_processed_data) and file_version attribute."
        )
    if handle.attrs["file_version"] == 1:
        if "dials" not in handle:
            raise ValueError(
                "Unable to understand h5 file as dials data format (no /dials at the top level)"
            )
        group = handle["dials"]
        if not isinstance(group, h5py.Group):
            raise ValueError(f"Expecting a HDF5 Group at {group.name}")
        if not len(group):
            raise ValueError("No data groups found in the file under /dials")
        for d in group.values():
            if not isinstance(d, h5py.Group):
                raise ValueError(
                    f"Expecting a HDF5 Group at {d.name} (second level of file)"
                )
            if not len(d):
                raise ValueError(f"No data groups found in the file under {d}")
            for g in d.values():
                if not isinstance(g, h5py.Group):
                    raise ValueError(
                        f"Expecting a HDF5 Group at {g.name} (third level of file)"
                    )
                # Note we allow empty tables to be stored, so no check on len(g) here
                if (
                    "identifiers" not in g.attrs
                ):  # Note this list is allowed to be empty
                    raise ValueError(
                        f"No 'identifiers' attribute found in the group {g.name}"
                    )
                if (
                    "experiment_ids" not in g.attrs
                ):  # Note this list is allowed to be empty
                    raise ValueError(
                        f"No 'experiment_ids' attribute found in the group {g.name}"
                    )
        # Get the group containing the reflection data
        g = handle["dials"]
        # get the last group at the second level, i.e. the most recent entry
        g = g[list(g.keys())[-1]]
        return g
    else:
        raise ValueError(f"file_version {handle.attrs['file_version']} not recognised")


class ReflectionListEncoder(object):
    """Encoder for the reflection data."""

    @staticmethod
    def encode(
        reflections: List[flex.reflection_table],
        handle: h5py.File,
        second_level_name: str = "processing",
    ) -> None:
        """Encode each reflection table to data in a hdf5 group."""

        handle.attrs["file_type"] = "dials_processed_data"
        handle.attrs["file_version"] = 1

        # Create the reflection data group if it hasn't already been created
        if "dials" in handle:
            top_group = handle["dials"]
        else:
            top_group = handle.create_group("dials", track_order=True)
        if "nx_reflections" in handle:
            nx_reflections = handle["nx_reflections"]
        else:
            nx_reflections = handle.create_group("nx_reflections", track_order=True)
        # Use a generic name 'processing' for now, could be optionally specific in
        # future e.g. 'find_spots' or 'index'
        if second_level_name in top_group:
            group = top_group[second_level_name]
        else:
            group = top_group.create_group(second_level_name, track_order=True)

        for table in reflections:
            # Allow storing either a single experiment or multi-experiment table.
            # Therefore use a generic 'group' name to avoid any reliance on this name
            # name as group_0, group_1 etc.
            n = len(group)
            this_group = group.create_group(f"group_{n}")
            this_nx_group = nx_reflections.create_group(f"group_{n}")
            this_nx_group.attrs["NX_class"] = "NXreflections"

            # Experiment identifiers and ids are required as part of our spec for this format.
            identifier_map = dict(table.experiment_identifiers())
            this_group.attrs["identifiers"] = list(identifier_map.values())
            this_group.attrs["experiment_ids"] = flumpy.to_numpy(
                flex.size_t(table.experiment_identifiers().keys())
            )
            ReflectionListEncoder.encode_columns(this_group, table, this_nx_group)

    @staticmethod
    def encode_columns(
        group: h5py.Group,
        table: flex.reflection_table,
        nx_group: h5py.Group,
        ignore: Optional[List[str]] = None,
    ) -> None:
        """Encode the columns of a reflection table."""

        for key, data in table.cols():
            if ignore and key in ignore:
                continue
            if isinstance(data, flex.shoebox):
                ReflectionListEncoder.encode_shoebox(group, data, key)
            elif isinstance(data, flex.frame_sliced_shoebox):
                ReflectionListEncoder.encode_frame_sliced_shoebox(group, data, key)
            elif isinstance(data, flex.int6):
                s = data.size()
                this_data = flumpy.to_numpy(data.as_int()).reshape(s, 6)
                group.create_dataset(
                    key,
                    data=this_data,
                    shape=this_data.shape,
                    dtype=this_data.dtype,
                    compression=column_compression(),
                )
            elif isinstance(data, flex.std_string):
                this_data = [s.encode("utf-8") for s in data]
                group.create_dataset(key, data=this_data, shape=(len(this_data),))
            else:
                this_data = flumpy.to_numpy(data)
                group.create_dataset(
                    key,
                    data=this_data,
                    shape=this_data.shape,
                    dtype=this_data.dtype,
                    compression=column_compression(),
                )
            # Create references to the data in the NXReflections group
            ref_dtype = h5py.special_dtype(ref=h5py.RegionReference)
            if key in dials_to_nx_names:
                nx_group[dials_to_nx_names[key]] = group[key]  # a reference
            elif key in dials_to_nx_names_split:
                for i, name in enumerate(dials_to_nx_names_split[key]):
                    nx_group.create_dataset(name, (1,), dtype=ref_dtype)
                    nx_group[name][0] = group[key].regionref[:, i]  # a region reference
                    # note, use region references to get the slice back as follows:
                    # e.g. h_ref = nx_group["h"][0] # contains a reference to the data array and region
                    # h = file_handle[h_ref][h_ref] # first index gets the array, second index the slice

    @staticmethod
    def encode_shoebox(group: h5py.Group, data: flex.shoebox, key: str):
        """Encode a column of shoeboxes."""
        sbdata, bg, mask = data.get_shoebox_data_arrays()
        panel = data.panels()
        bbox = data.bounding_boxes()
        data = flumpy.to_numpy(sbdata)
        bitshuffle = compression()
        sbox_group = group.create_group(key)
        sbox_group.create_dataset(
            "shoebox_data",
            data=data,
            shape=data.shape,
            dtype=data.dtype,
            compression=bitshuffle,
        )
        data = flumpy.to_numpy(bg)
        sbox_group.create_dataset(
            "shoebox_background",
            data=data,
            shape=data.shape,
            dtype=data.dtype,
            compression=bitshuffle,
        )
        data = flumpy.to_numpy(mask)
        sbox_group.create_dataset(
            "shoebox_mask",
            data=data,
            shape=data.shape,
            dtype=data.dtype,
            compression=bitshuffle,
        )
        s = bbox.size()
        this_data = flumpy.to_numpy(bbox.as_int()).reshape(s, 6)
        sbox_group.create_dataset(
            "bbox",
            data=this_data,
            shape=this_data.shape,
            dtype=this_data.dtype,
            compression=bitshuffle,
        )
        data = flumpy.to_numpy(panel)
        sbox_group.create_dataset(
            "panel",
            data=data,
            shape=data.shape,
            dtype=data.dtype,
            compression=bitshuffle,
        )

    @staticmethod
    def encode_frame_sliced_shoebox(
        group: h5py.Group, data: flex.frame_sliced_shoebox, key: str
    ):
        """Encode a column of frame sliced shoeboxes.

        The per-frame arrays vary in length from row to row, so they are stored
        concatenated, alongside the number of frames of each row.
        """
        bitshuffle = compression()
        fss_group = group.create_group(key)
        arrays = dict(
            zip(
                frame_sliced_shoebox_names[1:],
                data.get_frame_sliced_shoebox_data_arrays(),
            )
        )
        arrays["num_frames"] = data.num_frames()
        for name in frame_sliced_shoebox_names:
            this_data = flumpy.to_numpy(arrays[name])
            fss_group.create_dataset(
                name,
                data=this_data,
                shape=this_data.shape,
                dtype=this_data.dtype,
                compression=bitshuffle,
            )


class ReflectionListDecoder(object):
    """Decoder for the reflection data."""

    @staticmethod
    def decode(handle: h5py.File) -> List[flex.reflection_table]:
        """Decode the data to a list of reflection tables."""

        data_groups = validate_format_return_groups(
            handle
        )  # raises ValueError if not conforming to expected spec.

        # Create the list of reflection tables
        tables = []
        for dataset in data_groups.values():
            table = flex.reflection_table([])
            identifiers = dataset.attrs["identifiers"]
            experiment_ids = dataset.attrs["experiment_ids"]
            for n, v in zip(experiment_ids, identifiers):
                table.experiment_identifiers()[n] = v

            for key in dataset:
                if isinstance(dataset[key], h5py.Group):
                    if "num_frames" in dataset[key]:
                        # Decode the frame sliced shoebox data
                        table[key] = ReflectionListDecoder.decode_frame_sliced_shoebox(
                            dataset[key]
                        )
                        continue
                    # Decode all the shoebox data
                    shoebox_arrays: Dict[str, flumpy.FlexArray] = {}
                    names = [
                        "shoebox_data",
                        "shoebox_background",
                        "shoebox_mask",
                        "panel",
                        "bbox",
                    ]
                    for k in dataset[key].keys():
                        if k in names[:-1]:
                            shoebox_arrays[k] = flumpy.from_numpy(dataset[key][k][()])
                        elif k == "bbox":
                            shoebox_arrays[k] = flex.int6(
                                flumpy.from_numpy(dataset[key][k][()].flatten())
                            )
                        else:
                            raise RuntimeError(
                                f"Unrecognised elements {k} in {dataset[key]}"
                            )
                    if all(n in shoebox_arrays.keys() for n in names):
                        # Shoeboxes that were never allocated are written with
                        # empty pixel arrays: restore them unallocated.
                        allocate = len(shoebox_arrays["shoebox_data"]) > 0
                        table[key] = flex.shoebox(
                            shoebox_arrays["panel"],
                            shoebox_arrays["bbox"],
                            allocate=allocate,
                        )
                        if allocate:
                            dials_array_family_flex_ext.ShoeboxExtractFromData(
                                table[key],
                                shoebox_arrays["shoebox_data"],
                                shoebox_arrays["shoebox_background"],
                                shoebox_arrays["shoebox_mask"],
                            )
                else:
                    table[key] = ReflectionListDecoder.convert_array(dataset[key])

            tables.append(table)

        # Return the list of reflection tables (as stored on disk)
        return tables

    @staticmethod
    def decode_frame_sliced_shoebox(group: h5py.Group) -> flex.frame_sliced_shoebox:
        """Decode a group of concatenated per-frame arrays."""
        for k in group.keys():
            if k not in frame_sliced_shoebox_names:
                raise RuntimeError(f"Unrecognised elements {k} in {group}")
        arrays = {}
        for name in frame_sliced_shoebox_names:
            if name not in group:
                raise RuntimeError(f"Missing element {name} in {group}")
            arrays[name] = flumpy.from_numpy(group[name][()])
        return flex.frame_sliced_shoebox(**arrays)

    @staticmethod
    def convert_array(data: np.array) -> flumpy.FlexArray:
        # Must allow that the data were written by a program outside of DIALS, so no special
        # knowledge of flex types should be assumed.
        if len(data.shape) == 2:
            if data.shape[1] == 3 and np.issubdtype(data.dtype, np.integer):
                # there is no such thing as flex.vec3_int, so this must be a miller index
                new = flumpy.miller_index_from_numpy(data[()])
            elif data.shape[1] == 3 or data.shape[1] == 2:  # vec3 or vec2 double
                new = flumpy.vec_from_numpy(data[()])
            elif data.shape[1] == 6 and np.issubdtype(data.dtype, np.integer):
                new = flex.int6(flumpy.from_numpy(data[()].flatten()))
                # N.B. flumpy could support this - but int6 only currently defined in dials, so would have to
                # move that to dxtbx first.
            else:
                raise RuntimeError(
                    f"Unrecognised 2D data dimensions/types: {data.shape} (expected shape (N,m)) where m is 2,3 or 6"
                )
        elif len(data.shape) == 1:
            if data.dtype == np.dtype("O"):  # "object type", for flex.std_string
                new = flex.std_string([s.decode("utf-8") for s in data])
            else:
                new = flumpy.from_numpy(data[()])
        elif len(data.shape) == 3:
            if data.shape[1] == 3 and data.shape[2] == 3:
                # it's a mat3 double
                new = flumpy.mat3_from_numpy(data[()])
            else:
                raise RuntimeError(
                    f"Unrecognised 3D data dimensions: {data.shape} (expected shape (N,3,3))"
                )

        else:
            raise RuntimeError(
                f"Unrecognised data dimensions: {data.shape}. Only 1D, 2D or 3D data supported."
            )
        return new


class HDF5TableFile:
    """
    Interface to on-disk representation of reflection data in hdf5 format.
    """

    def __init__(self, filename: str, mode="w") -> None:
        """Open the file with the given mode."""
        # h5py raises OSError if not a hdf5 file
        self._handle = h5py.File(filename, mode, libver="latest")

    def close(self) -> None:
        """Close the file."""
        self._handle.close()
        del self._handle

    def __enter__(self) -> HDF5TableFile:
        return self

    def __exit__(self, exc_type, exc_value, exc_traceback) -> None:
        self.close()

    def set_data(
        self, data: List[flex.reflection_table], encoder: ReflectionListEncoder
    ) -> None:
        """Set the model data using the supplied encoder."""
        encoder.encode(data, self._handle)

    def get_data(self, decoder: ReflectionListDecoder) -> List[flex.reflection_table]:
        """Get the model data using the supplied decoder."""
        return decoder.decode(self._handle)

    def add_tables(self, reflections: List[flex.reflection_table]) -> None:
        """
        Set the reflection data.

        Saves each table in the list of tables to a separate HDF5 group on disk.
        """
        self.set_data(reflections, ReflectionListEncoder())

    def get_tables(self) -> List[flex.reflection_table]:
        """
        Get the reflection data.

        This returns a list of the reflection tables as stored on disk.

        Each table may contain data from multiple 'experiments' or a single experiment.
        """
        return self.get_data(ReflectionListDecoder())
