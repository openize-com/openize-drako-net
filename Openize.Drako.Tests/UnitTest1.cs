using Openize.Drako;
using Openize.Drako.Utils;
using System.Buffers.Binary;
using System.Numerics;
using System.Runtime.CompilerServices;
using System.Runtime.InteropServices;
using System.Text;

namespace Openize.Drako.Tests;

[TestClass]
public class UnitTest1
{
    [TestMethod]
    public void DecodeFromDrcFile()
    {
        var cube = File.ReadAllBytes(@"TestData/cube.drc");
        var dm = Draco.Decode(cube);
        var opt = new DracoEncodeOptions();
        var bytes = Draco.Encode(dm, opt);
        var dm2 = Draco.Decode(bytes);
        Assert.IsNotNull(dm2);
        Assert.AreEqual(3, dm2.NumAttributes);
        var attr = dm2.GetNamedAttribute(AttributeType.Position);
        Assert.IsNotNull(attr);
    }
    [TestMethod]
    public void EncodeMeshToDrcWithImplicitUVNormalMapping()
    {

        Vector3[] controlPoints = new Vector3[]
        {
                new Vector3( -5, 0, 5.0f),
                new Vector3( 5, 0, 5.0f),
                new Vector3( 5, 10, 5.0f),
                new Vector3( -5, 10, 5.0f),
                new Vector3( -5, 0, -5.0f),
                new Vector3( 5, 0, -5.0f),
                new Vector3( 5, 10, -5.0f),
                new Vector3( -5, 10, -5.0f)
        };
        Vector3[] normals = new Vector3[]
        {
                new Vector3( -1, 0, 0.0f),
                new Vector3( 1, 0, 0.0f),
                new Vector3( 0, 1, 0.0f),
                new Vector3( 0, 1, 0.0f),
                new Vector3( 0, 0, -1.0f),
                new Vector3( 0, 0, -1.0f),
                new Vector3( 0, -1, 0.0f),
                new Vector3( 0, -1, 0.0f)
        };
        Vector2[] uv = new Vector2[]
        {
                new Vector2( -1, 0),
                new Vector2( 1, 0),
                new Vector2( 0, 1),
                new Vector2( 0, 1),
                new Vector2( 0, 0),
                new Vector2( 0, 0),
                new Vector2( 0, -1),
                new Vector2( 0, -1)
        };

        int[] indices = new int[]
        {
                0,1,2, 0, 2, 3, // Front face (Z+)
                1,5,6, 1, 6, 2, // Right side (X+)
                5,4,7, 5, 7, 6, // Back face (Z-)
                4,0,3, 4, 3, 7, // Left side (X-)
                0,4,5, 0, 5, 1, // Bottom face (Y-)
                3,2,6, 3, 6, 7 // Top face (Y+)
        };


        var mesh = new DracoMesh();
        //construct an attribute for position, with type float[3], 
        var attrPos = PointAttribute.Wrap(AttributeType.Position, controlPoints);
        mesh.AddAttribute(attrPos);

        //construct attribute for normal, with type float[3], 
        var attrNormal = PointAttribute.Wrap(AttributeType.Normal, normals);
        mesh.AddAttribute(attrNormal);

        //construct attribute for uv, with type float[2], 
        var attrUV = PointAttribute.Wrap(AttributeType.TexCoord, uv);
        mesh.AddAttribute(attrUV);

        //add triangle indices
        mesh.Indices.AddRange(indices);
        //number of the control points, it's required for the encoder to produce correct result.
        mesh.NumPoints = 8;
        //You can also use following methods to deduplicate the attributes to reduce the file size
        //mesh.DeduplicateAttributeValues();
        //mesh.DeduplicatePointIds();

        var opt = new DracoEncodeOptions();
        var drcBytes = Draco.Encode(mesh, opt);
        var mesh2 = (DracoMesh)Draco.Decode(drcBytes);
        Assert.IsNotNull(mesh2);

    }

    [TestMethod]
    public void EncodeMeshWithExplicitUVNormalMapping()
    {

        Vector3[] controlPoints = new Vector3[]
        {
                new Vector3( -5, 0, 5.0f),
                new Vector3( 5, 0, 5.0f),
                new Vector3( 5, 10, 5.0f),
                new Vector3( -5, 10, 5.0f),
                new Vector3( -5, 0, -5.0f),
                new Vector3( 5, 0, -5.0f),
                new Vector3( 5, 10, -5.0f),
                new Vector3( -5, 10, -5.0f)
        };
        Vector3[] normals = new Vector3[]
        {
                new Vector3( -1, 0, 0f),
        };
        Vector2[] uv = new Vector2[]
        {
                new Vector2( -1, 0f),
        };

        int[] indices = new int[]
        {
                0,1,2, 0, 2, 3, // Front face (Z+)
                1,5,6, 1, 6, 2, // Right side (X+)
                5,4,7, 5, 7, 6, // Back face (Z-)
                4,0,3, 4, 3, 7, // Left side (X-)
                0,4,5, 0, 5, 1, // Bottom face (Y-)
                3,2,6, 3, 6, 7 // Top face (Y+)
        };


        var mesh = new DracoMesh();
        //construct an attribute for position, with type float[3], 
        var attrPos = PointAttribute.Wrap(AttributeType.Position, controlPoints);
        mesh.AddAttribute(attrPos);

        //construct an attribute for normal, with type float[3], 
        var attrNormal = PointAttribute.Wrap(AttributeType.Normal, normals);
        var attrUV = PointAttribute.Wrap(AttributeType.TexCoord, uv);

        //These two attributes are not aware of the size of position data
        //need to explicit call this to allocate its internal memory before calling SetPointMapEntry
        attrUV.SetExplicitMapping(controlPoints.Length);
        attrNormal.SetExplicitMapping(controlPoints.Length);
        for (int i = 0; i < controlPoints.Length; i++)
        {
            attrUV.SetPointMapEntry(i, 0);
            attrNormal.SetPointMapEntry(i, 0);
        }
        mesh.AddAttribute(attrNormal);
        mesh.AddAttribute(attrUV);

        //add triangle indices
        mesh.Indices.AddRange(indices);
        //number of the control points, it's required for the encoder to produce correct result.
        mesh.NumPoints = 8;
        //You can also use following methods to deduplicate the attributes to reduce the file size
        //mesh.DeduplicateAttributeValues();
        //mesh.DeduplicatePointIds();

        var opt = new DracoEncodeOptions();
        var drcBytes = Draco.Encode(mesh, opt);
        var mesh2 = (DracoMesh)Draco.Decode(drcBytes);
        Assert.IsNotNull(mesh2);

    }

    [TestMethod]
    public void DecodeMetadataWith128To255ByteNames()
    {
        var key128 = new string('a', 128);
        var key255 = new string('b', 255);
        var subMetadataName200 = new string('c', 200);
        var nestedKey = "nested";

        var val128 = System.Text.Encoding.UTF8.GetBytes("value-128");
        var val255 = System.Text.Encoding.UTF8.GetBytes("value-255");
        var nestedVal = System.Text.Encoding.UTF8.GetBytes("nested-value");

        var bytes = new List<byte>
        {
            // Draco header: "DRACO", version 2.2, TriangularMesh (1), Sequential (0), flags = 0x8000 (MetadataFlagMask)
            (byte)'D', (byte)'R', (byte)'A', (byte)'C', (byte)'O',
            2, 2,
            1, // EncodedGeometryType.TriangularMesh
            0, // DracoEncodingMethod.Sequential
            0x00, 0x80 // flags = MetadataFlagMask (little-endian)
        };

        // Metadata section: 0 attribute metadata entries
        WriteVarintU32(bytes, 0);

        // Root GeometryMetadata: 2 entries (lengths 128 and 255) + 1 sub-metadata (name length 200)
        WriteVarintU32(bytes, 2);
        WriteMetadataEntry(bytes, key128, val128);
        WriteMetadataEntry(bytes, key255, val255);

        WriteVarintU32(bytes, 1); // numSubMetadata = 1
        WriteMetadataName(bytes, subMetadataName200);
        WriteVarintU32(bytes, 1); // sub-metadata numEntries = 1
        WriteMetadataEntry(bytes, nestedKey, nestedVal);
        WriteVarintU32(bytes, 0); // sub-metadata numSubMetadata = 0

        // Minimal sequential mesh geometry: 1 face (0, 1, 2), 3 points, connectivityMethod = 1, 0 attributes
        WriteVarintU32(bytes, 1);
        WriteVarintU32(bytes, 3);
        bytes.Add(1); // connectivityMethod = 1 (direct indices, uint8 since numPoints < 256)
        bytes.Add(0);
        bytes.Add(1);
        bytes.Add(2);
        bytes.Add(0); // 0 attribute decoders

        var mesh = (DracoMesh)Draco.Decode(bytes.ToArray());

        Assert.IsNotNull(mesh);
        Assert.AreEqual(1, mesh.NumFaces);
        Assert.AreEqual(3, mesh.NumPoints);
        CollectionAssert.AreEqual(new[] { 0, 1, 2 }, mesh.Indices.ToArray());

        var metadatasProp = typeof(DracoPointCloud).GetProperty(
            "Metadatas",
            System.Reflection.BindingFlags.Instance | System.Reflection.BindingFlags.NonPublic);
        Assert.IsNotNull(metadatasProp);
        var metadatas = (List<GeometryMetadata>?)metadatasProp.GetValue(mesh);
        Assert.IsNotNull(metadatas);
        Assert.AreEqual(1, metadatas.Count);

        var metadata = metadatas[0];
        Assert.IsTrue(metadata.Entries.ContainsKey(key128));
        CollectionAssert.AreEqual(val128, metadata.Entries[key128]);
        Assert.IsTrue(metadata.Entries.ContainsKey(key255));
        CollectionAssert.AreEqual(val255, metadata.Entries[key255]);

        Assert.IsTrue(metadata.SubMetadata.ContainsKey(subMetadataName200));
        var subMetadata = metadata.SubMetadata[subMetadataName200];
        Assert.IsTrue(subMetadata.Entries.ContainsKey(nestedKey));
        CollectionAssert.AreEqual(nestedVal, subMetadata.Entries[nestedKey]);
    }

    private static void WriteMetadataName(List<byte> output, string name)
    {
        var nameBytes = System.Text.Encoding.UTF8.GetBytes(name);
        Assert.IsTrue(nameBytes.Length <= byte.MaxValue);
        output.Add((byte)nameBytes.Length); // Draco spec: UI8 name length (0..255)
        output.AddRange(nameBytes);
    }

    private static void WriteMetadataEntry(List<byte> output, string key, byte[] value)
    {
        WriteMetadataName(output, key);
        WriteVarintU32(output, (uint)value.Length); // Draco spec: varint value length
        output.AddRange(value);
    }

    private static void WriteVarintU32(List<byte> output, uint value)
    {
        while (value >= 0x80)
        {
            output.Add((byte)((value & 0x7F) | 0x80));
            value >>= 7;
        }
        output.Add((byte)value);
    }
}
