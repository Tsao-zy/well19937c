import java.io.PrintWriter;
import java.lang.reflect.Field;

/**
 * Dumps FastMath's LN_MANT table as C99 hex-float literals.
 *
 * Used to (re)generate src/well19937c/ln_mant_table.h. Only needed when
 * re-targeting a different commons-math3 version; the committed header was
 * generated from commons-math3 3.6.1.
 *
 * Usage:
 *   javac -cp commons-math3-3.6.1.jar -d . DumpLnMant.java
 *   java -cp commons-math3-3.6.1.jar:. DumpLnMant ln_mant_table.h
 */
public final class DumpLnMant {
    public static void main(String[] args) throws Exception {
        if (args.length != 1) {
            System.err.println("usage: DumpLnMant <output.h>");
            System.exit(2);
        }

        Class<?> cls = Class.forName("org.apache.commons.math3.util.FastMath$lnMant");
        Field field = cls.getDeclaredField("LN_MANT");
        field.setAccessible(true);
        double[][] table = (double[][]) field.get(null);

        PrintWriter out = new PrintWriter(args[0], "UTF-8");
        out.println("/* Generated from Apache Commons Math 3.6.1 FastMath lnMant.LN_MANT.");
        out.println(" * Do not edit by hand; regenerate with tools/DumpLnMant.java. */");
        out.println("#define LN_MANT_LEN " + table.length);
        out.println("static const double LN_MANT[LN_MANT_LEN][2] = {");
        for (double[] row : table) {
            out.println("    {" + String.format("%a", row[0]) + ", "
                    + String.format("%a", row[1]) + "},");
        }
        out.println("};");
        out.close();

        System.out.println("wrote " + table.length + " rows to " + args[0]);
    }
}
