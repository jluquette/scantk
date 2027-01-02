public class JacobianDump {
    public static void main(String[] a) throws Exception {
        try (java.io.DataOutputStream o = new java.io.DataOutputStream(new java.io.BufferedOutputStream(new java.io.FileOutputStream("java.bin")))) {
            for (int k = 0; k <= 80000; k++) {
                o.writeLong(Double.doubleToRawLongBits(Math.log10(1.0 + Math.pow(10.0, -k * 0.0001))));
            }
            // also a few values used elsewhere
            o.writeLong(Double.doubleToRawLongBits(Math.log10(2.0)));
            o.writeLong(Double.doubleToRawLongBits(Math.log10(1.0)));
        }
    }
}
