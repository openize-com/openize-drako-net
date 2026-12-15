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
    public void DecodeSequentialMeshWithLargeCompressedIndicesDoesNotStackOverflow()
    {
        // 150,000 faces * 3 indices * 4 bytes = 1.8 MB, which exceeds a 1 MB
        // thread stack if stack-allocated in MeshSequentialDecoder.
        const int numFaces = 150_000;
        const int numPoints = numFaces * 3 + 1;

        var drcBytes = BuildSequentialCompressedIndicesDracoMesh(numFaces, numPoints);

        DracoMesh? mesh = null;
        Exception? exception = null;
        var thread = new Thread(() =>
        {
            try
            {
                mesh = (DracoMesh)Draco.Decode(drcBytes);
            }
            catch (Exception ex)
            {
                exception = ex;
            }
        }, maxStackSize: 1024 * 1024);
        thread.Start();
        thread.Join();

        Assert.IsNull(exception, exception?.ToString());
        Assert.IsNotNull(mesh);
        Assert.AreEqual(numFaces, mesh.NumFaces);
        Assert.AreEqual(numPoints, mesh.NumPoints);

        // Every decoded symbol is 2 (indexDiff = +1), so indices are 1, 2, 3, ..., numFaces * 3.
        Assert.AreEqual(1, mesh.Indices[0]);
        Assert.AreEqual(2, mesh.Indices[1]);
        Assert.AreEqual(3, mesh.Indices[2]);
        Assert.AreEqual(numFaces * 3, mesh.Indices[numFaces * 3 - 1]);
    }

    private static byte[] BuildSequentialCompressedIndicesDracoMesh(int numFaces, int numPoints)
    {
        var bytes = new List<byte>
        {
            // Draco header: "DRACO", version 2.2, TriangularMesh (1), Sequential (0), flags = 0
            (byte)'D', (byte)'R', (byte)'A', (byte)'C', (byte)'O',
            2, 2,
            1, // EncodedGeometryType.TriangularMesh
            0, // DracoEncodingMethod.Sequential
            0, 0
        };

        WriteVarintU32(bytes, (uint)numFaces);
        WriteVarintU32(bytes, (uint)numPoints);

        bytes.Add(0); // connectivityMethod = 0 (compressed indices -> DecodeAndDecompressIndices)
        bytes.Add(1); // symbol encoding scheme = 1 (Raw)
        bytes.Add(2); // maxBitLength = 2 (ransPrecisionBits = 12, ransPrecision = 4096)

        // rANS probability table: 3 symbols, P(0)=0, P(1)=0, P(2)=4096
        WriteVarintU32(bytes, 3);
        bytes.Add(0x00); // symbol 0: prob = 0
        bytes.Add(0x00); // symbol 1: prob = 0
        bytes.Add(0x01); // symbol 2: extraBytes = 1, low 6 bits = 0
        bytes.Add(0x40); // symbol 2: high bits = 0x40 << 6 = 4096

        // rANS encoded buffer: 1 byte (0x00) -> state = lRansBase; every symbol decodes as 2
        WriteVarintU32(bytes, 1);
        bytes.Add(0x00);

        // Attributes: 0 attribute decoders
        bytes.Add(0);

        return bytes.ToArray();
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
