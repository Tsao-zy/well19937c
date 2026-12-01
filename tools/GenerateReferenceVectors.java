import org.apache.commons.math3.random.Well19937c;

/**
 * Regenerates tests/data/reference_vectors.json from the real Java library.
 *
 * The JSON records, for several seeds, the raw 32-bit words returned by
 * {@code nextInt()} and the IEEE-754 bit patterns of {@code nextGaussian()}.
 * Bit patterns are used instead of decimal text so the comparison is exact.
 *
 * Usage:
 *   javac -cp commons-math3-3.6.1.jar -d . GenerateReferenceVectors.java
 *   java -cp commons-math3-3.6.1.jar:. GenerateReferenceVectors 256 > reference_vectors.json
 */
public final class GenerateReferenceVectors {

    private static final int[] SEEDS = {0, 1, 123, 5489, 20210616, 20210617};

    public static void main(String[] args) {
        int count = args.length > 0 ? Integer.parseInt(args[0]) : 256;

        StringBuilder json = new StringBuilder();
        json.append("{\n");
        json.append("  \"generated_by\": \"org.apache.commons.math3.random.Well19937c\",\n");
        json.append("  \"commons_math3_version\": \"3.6.1\",\n");
        json.append("  \"count\": ").append(count).append(",\n");
        json.append("  \"seeds\": {\n");

        for (int s = 0; s < SEEDS.length; s++) {
            int seed = SEEDS[s];

            Well19937c raw = new Well19937c(seed);
            Well19937c gauss = new Well19937c(seed);

            json.append("    \"").append(seed).append("\": {\n");

            json.append("      \"raw\": [");
            for (int i = 0; i < count; i++) {
                if (i > 0) {
                    json.append(", ");
                }
                json.append('"').append(String.format("%08x", raw.nextInt())).append('"');
            }
            json.append("],\n");

            json.append("      \"gaussian_bits\": [");
            for (int i = 0; i < count; i++) {
                if (i > 0) {
                    json.append(", ");
                }
                json.append('"')
                    .append(String.format("%016x", Double.doubleToRawLongBits(gauss.nextGaussian())))
                    .append('"');
            }
            json.append("]\n");

            json.append("    }").append(s + 1 < SEEDS.length ? "," : "").append("\n");
        }

        json.append("  }\n");
        json.append("}\n");
        System.out.print(json);
    }
}
