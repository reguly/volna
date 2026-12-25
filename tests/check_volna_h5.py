#!/usr/bin/env python3
"""Check datasets written by volna2hdf5."""

import sys

import h5py


def fail(message):
    print("FAIL " + message, file=sys.stderr)
    raise SystemExit(1)


def text(dataset):
    value = dataset[()]
    if isinstance(value, bytes):
        return value.decode()
    return str(value)


def main():
    if len(sys.argv) < 3:
        fail("usage: check_volna_h5.py file.h5 key=value ...")

    path = sys.argv[1]
    expect = {}
    for item in sys.argv[2:]:
        if "=" not in item:
            fail("expected key=value, got %s" % item)
        key, value = item.split("=", 1)
        expect[key] = value

    with h5py.File(path, "r") as handle:
        for key in (
            "cells",
            "nodes",
            "edges",
            "cellsToNodes",
            "cellsToCells",
            "cellsToEdges",
            "edgesToCells",
            "nodeCoords",
            "values",
            "CFL",
            "ftime",
            "dtmax",
            "g",
            "numEvents",
        ):
            if key not in handle:
                fail("%s is missing %s" % (path, key))

        # OP2 writes each set size as a one-element dataset.
        cells = int(handle["cells"][0])

        if "ncell" in expect and cells != int(expect["ncell"]):
            fail("%s has %d cells, expected %s" % (path, cells, expect["ncell"]))

        if "cfl" in expect:
            got = float(handle["CFL"][0])
            want = float(expect["cfl"])
            if abs(got - want) > 1e-5:
                fail("%s CFL is %s, expected %s" % (path, got, want))

        if "mn" in expect:
            got = float(handle["Mn"][0])
            want = float(expect["mn"])
            if abs(got - want) > 1e-5:
                fail("%s Mn is %s, expected %s" % (path, got, want))

        if "ftime" in expect:
            got = float(handle["ftime"][0])
            want = float(expect["ftime"])
            if abs(got - want) > 1e-5:
                fail("%s ftime is %s, expected %s" % (path, got, want))

        if "g" in expect:
            got = float(handle["g"][0])
            want = float(expect["g"])
            if abs(got - want) > 1e-5:
                fail("%s g is %s, expected %s" % (path, got, want))

        if "spherical" in expect:
            got = int(handle["Spherical"][0])
            if got != int(expect["spherical"]):
                fail("%s Spherical is %s, expected %s" % (path, got, expect["spherical"]))

        if "nx" in expect and int(handle["nx"][0]) != int(expect["nx"]):
            fail("%s nx is %s, expected %s" % (path, int(handle["nx"][0]), expect["nx"]))

        events = []
        count = int(handle["numEvents"][0])
        for index in range(count):
            events.append(text(handle["event_className%d" % index]))
        if "events" in expect:
            want = expect["events"].split(",")
            if events != want:
                fail("%s events are %s, expected %s" % (path, events, want))

        if "nevents" in expect and count != int(expect["nevents"]):
            fail("%s has %d events, expected %s" % (path, count, expect["nevents"]))

        if "bathy" in expect:
            name = expect["bathy"]
            if name not in handle:
                fail("%s is missing bathymetry dataset %s" % (path, name))

        if "bathycount" in expect:
            found = sum(1 for name in handle if name.startswith("initBathymetry"))
            if found != int(expect["bathycount"]):
                fail("%s has %d bathymetry datasets, expected %s" % (path, found, expect["bathycount"]))

        for key, want in expect.items():
            if not key.startswith("formula"):
                continue
            index = key[len("formula"):]
            dataset = "event_formula%s" % index
            if dataset not in handle:
                fail("%s is missing %s" % (path, dataset))
            got = text(handle[dataset])
            if got != want:
                fail("%s %s is %r, expected %r" % (path, dataset, got, want))

        if expect.get("lifted") == "1" and "liftedCells" not in handle:
            fail("%s is missing liftedCells" % path)

    print("check_volna_h5: ok")


if __name__ == "__main__":
    main()
