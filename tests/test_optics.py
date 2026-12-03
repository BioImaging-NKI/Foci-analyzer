"""Reading the optics (for deconvolution) from the metadata."""

import xml.etree.ElementTree as ET

import numpy as np
import tifffile

from foci_analyzer import io

OME = """<?xml version="1.0" encoding="UTF-8"?>
<OME xmlns="http://www.openmicroscopy.org/Schemas/OME/2016-06">
  <Instrument ID="Instrument:0">
    <Objective ID="Objective:0" Model="UPLXAPO60XO" LensNA="1.42" NominalMagnification="60" Immersion="Oil"/>
  </Instrument>
  <Image ID="Image:0">
    <ObjectiveSettings ID="Objective:0" RefractiveIndex="1.518"/>
    <Pixels ID="Pixels:0" DimensionOrder="XYZCT" Type="uint16" SizeX="8" SizeY="8" SizeZ="1" SizeC="2" SizeT="1"
            PhysicalSizeX="0.1" PhysicalSizeY="0.1">
      <Channel ID="Channel:0:0" AcquisitionMode="LaserScanningConfocalMicroscopy" ExcitationWavelength="488"
               EmissionWavelength="520" PinholeSize="26.8"/>
      <Channel ID="Channel:0:1" AcquisitionMode="LaserScanningConfocalMicroscopy" ExcitationWavelength="640"
               EmissionWavelength="680"/>
    </Pixels>
  </Image>
</OME>"""


def test_objective_name():
    assert io._objective_na("HC PL APO CS2  63.0x1.40 OIL  UV") == (1.4, "oil")
    assert io._objective_na("Plan-Apochromat 40x/0.95 Korr M27") == (0.95, None)
    assert io._objective_na("HC PL APO 63x/1.20 W CORR") == (1.2, None)
    assert io._objective_na("HC FLUOTAR L 25x/0.95 WATER") == (0.95, "water")
    assert io._objective_na("") == (None, None)


def test_optics_dict():
    o = io._optics("widefield", "1.4", None, "Oil", "x", [488], ["520", "abc"], None, channels=3)
    assert o["immersion_index"] == 1.518
    assert o["emission"] == [520.0, None, None] and o["excitation"] == [488.0, None, None]
    assert o["pinhole"] == [None, None, None]
    assert io._optics(channels=2) is None
    assert io._modality("LaserScanningConfocalMicroscopy") == "confocal"
    assert io._modality("SpinningDiskConfocal") == "confocal"
    assert io._modality("WideField") == "widefield"
    assert io._modality("Airyscan") is None


def test_ome_optics():
    o = io._ome_optics(OME, 2)
    assert o["modality"] == "confocal" and o["NA"] == 1.42 and o["immersion_index"] == 1.518
    assert o["emission"] == [520.0, 680.0] and o["excitation"] == [488.0, 640.0]
    # 26.8 µm at the pinhole = 1 Airy unit for 60x/1.42 at 520 nm (1.22 × 0.52 / 1.42 × 60)
    assert abs(o["pinhole"][0] - 1.0) < 0.01 and o["pinhole"][1] is None
    assert io._ome_optics("not xml", 2) is None


def test_ome_tiff_has_optics(tmp_path):
    p = tmp_path / "a.ome.tif"
    tifffile.imwrite(p, np.zeros((2, 8, 8), np.uint16), description=OME, metadata=None)
    _, info = io.read_image(p)
    assert info.optics is not None and info.optics["NA"] == 1.42


def test_lif_optics_from_xml():
    xml = ET.fromstring("""<Image><Attachment Name="HardwareSetting">
      <FilterSettingRecord ObjectName="DMI6000 Turret" Attribute="Objective" Variant="HC PL APO CS2 63.0x1.40 OIL"/>
      <ATLConfocalSettingDefinition PinholeAiry="1.0"/>
      <ATLConfocalSettingDefinition PinholeAiry="1.0">
        <DetectorList><Detector Channel="1" IsActive="1"/><Detector Channel="2" IsActive="0"/></DetectorList>
        <LaserLineSetting LaserLine="405" IntensityDev="5"/><LaserLineSetting LaserLine="488" IntensityDev="0"/>
        <MultiBand Channel="1" LeftWorld="415" RightWorld="475"/>
      </ATLConfocalSettingDefinition>
      <ATLConfocalSettingDefinition PinholeAiry="1.0">
        <DetectorList><Detector Channel="2" IsActive="1"/></DetectorList>
        <LaserLineSetting LaserLine="488" IntensityDev="7"/>
        <MultiBand Channel="2" LeftWorld="500" RightWorld="550"/>
      </ATLConfocalSettingDefinition>
    </Attachment></Image>""")
    o = io._lif_optics(xml, 2)
    assert o["modality"] == "confocal" and o["NA"] == 1.4 and o["immersion_index"] == 1.518
    assert o["emission"] == [445.0, 525.0] and o["excitation"] == [405.0, 488.0]
    assert io._lif_optics(xml, 3)["emission"] == [None, None, None]  # channels do not match the detectors
