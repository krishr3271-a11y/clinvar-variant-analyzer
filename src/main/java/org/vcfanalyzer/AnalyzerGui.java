package org.vcfanalyzer;

import java.awt.BorderLayout;
import java.awt.Component;
import java.awt.Container;
import java.awt.Desktop;
import java.awt.Dimension;
import java.awt.FlowLayout;
import java.awt.Font;
import java.awt.GridBagConstraints;
import java.awt.GridBagLayout;
import java.awt.GridLayout;
import java.awt.Insets;
import java.awt.Rectangle;
import java.awt.event.WindowAdapter;
import java.awt.event.WindowEvent;
import java.io.ByteArrayOutputStream;
import java.io.File;
import java.io.IOException;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.ExecutionException;
import java.util.prefs.Preferences;
import javax.swing.BorderFactory;
import javax.swing.Box;
import javax.swing.BoxLayout;
import javax.swing.JButton;
import javax.swing.JCheckBox;
import javax.swing.JComboBox;
import javax.swing.JComponent;
import javax.swing.JFileChooser;
import javax.swing.JFrame;
import javax.swing.JLabel;
import javax.swing.JOptionPane;
import javax.swing.JPanel;
import javax.swing.JProgressBar;
import javax.swing.JScrollPane;
import javax.swing.JSpinner;
import javax.swing.JSplitPane;
import javax.swing.JTextArea;
import javax.swing.JTextField;
import javax.swing.Scrollable;
import javax.swing.SpinnerNumberModel;
import javax.swing.SwingUtilities;
import javax.swing.SwingWorker;
import javax.swing.UIManager;
import javax.swing.UnsupportedLookAndFeelException;
import javax.swing.WindowConstants;
import javax.swing.filechooser.FileNameExtensionFilter;

/**
 * Swing front end. The form is turned into the same arguments the command line takes and
 * parsed by {@link CliOptions}, so validation, filtering and reports are identical to the CLI.
 * The analysis runs on a background thread; its console summary is shown in the log pane.
 */
final class AnalyzerGui {

    /** Command-line value and label for each clinical significance checkbox. */
    private static final String[][] SIGNIFICANCE = {
            {"pathogenic", "Pathogenic"},
            {"likely_pathogenic", "Likely pathogenic"},
            {"vus", "Uncertain (VUS)"},
            {"conflicting", "Conflicting"},
            {"likely_benign", "Likely benign"},
            {"benign", "Benign"},
            {"drug_response", "Drug response"},
    };

    /** Command-line value and label for each variant type checkbox. */
    private static final String[][] TYPES = {
            {"snv", "SNV"},
            {"insertion", "Insertion"},
            {"deletion", "Deletion"},
            {"mnv", "MNV"},
            {"complex", "Complex"},
            {"symbolic", "Symbolic / SV"},
    };

    private static final String[] STARS = {"Any", "0 or more", "1 or more", "2 or more", "3 or more", "4"};

    private final Preferences prefs = Preferences.userNodeForPackage(AnalyzerGui.class);

    private final JTextField inputField = new JTextField();
    private final JTextField genesField = new JTextField();
    private final Map<String, JCheckBox> significanceBoxes = checkBoxes(SIGNIFICANCE);
    private final JComboBox<String> starsBox = new JComboBox<>(STARS);
    private final JTextField chromField = new JTextField();
    private final JTextField regionField = new JTextField();
    private final Map<String, JCheckBox> typeBoxes = checkBoxes(TYPES);
    private final JTextField maxAfField = new JTextField();
    private final JTextField minQualField = new JTextField();
    private final JCheckBox passOnlyBox = new JCheckBox("Only FILTER = PASS records");

    private final JTextField outDirField = new JTextField();
    private final JTextField nameField = new JTextField();
    private final JCheckBox htmlBox = new JCheckBox("HTML report", true);
    private final JCheckBox csvBox = new JCheckBox("Variant CSV", true);
    private final JCheckBox statsBox = new JCheckBox("Statistics CSV", false);

    private final JTextField afFieldsField = new JTextField(String.join(",", CliOptions.DEFAULT_AF_FIELDS));
    private final JTextField titleField = new JTextField();
    private final JSpinner maxRowsSpinner = new JSpinner(new SpinnerNumberModel(2000, 0, 10_000_000, 500));
    private final JSpinner topSpinner = new JSpinner(new SpinnerNumberModel(15, 1, 1000, 1));

    private final JButton runButton = new JButton("Run analysis");
    private final JButton cancelButton = new JButton("Cancel");
    private final JButton openHtmlButton = new JButton("Open HTML report");
    private final JButton showFolderButton = new JButton("Show output folder");
    private final JProgressBar progressBar = new JProgressBar();
    private final JLabel statusLabel = new JLabel("Choose a VCF file to begin.");
    private final JTextArea logArea = new JTextArea();

    private final JPanel formPanel = new WidthTrackingPanel();
    private JFrame frame;

    /** The report name last filled in from the input file, so it can follow a new input choice. */
    private String autoName = "";
    private volatile Thread runner;
    private volatile boolean cancelRequested;
    private boolean running;
    private Path lastHtml;
    private Path lastOutDir;

    /** Opens the window on the Swing event thread. */
    static void launch() {
        System.setProperty("apple.awt.application.name", "VCF Analyzer");
        SwingUtilities.invokeLater(() -> {
            try {
                UIManager.setLookAndFeel(UIManager.getSystemLookAndFeelClassName());
            } catch (ReflectiveOperationException | UnsupportedLookAndFeelException ignored) {
                // Keep Swing's default look.
            }
            new AnalyzerGui().show();
        });
    }

    AnalyzerGui() {
        buildForm();
        wireActions();
    }

    // ---------------------------------------------------------------- layout

    private void buildForm() {
        formPanel.setLayout(new BoxLayout(formPanel, BoxLayout.Y_AXIS));
        formPanel.setBorder(BorderFactory.createEmptyBorder(8, 8, 4, 8));

        Section input = new Section("Input");
        input.row("VCF file", withButton(inputField, "Browse…", this::chooseInput), "plain .vcf or .vcf.gz");
        add(input);

        Section filters = new Section("Filters (all optional; a variant must pass every filter set)");
        filters.row("Genes", genesField, "comma-separated, e.g. BRCA1, BRCA2");
        filters.row("Clinical significance", grid(significanceBoxes, 4), null);
        filters.row("Review stars", left(starsBox), "minimum ClinVar gold stars");
        filters.row("Chromosomes", chromField, "e.g. 17, 13");
        filters.row("Region", regionField, "e.g. 17:43044295-43125483");
        filters.row("Variant type", grid(typeBoxes, 3), null);
        filters.row("Max allele frequency", maxAfField, "e.g. 0.001; variants without AF are kept");
        filters.row("Min QUAL", minQualField, "for call sets; removes every ClinVar record");
        filters.row("", passOnlyBox, "for call sets; removes every ClinVar record");
        add(filters);

        Section outputs = new Section("Outputs");
        outputs.row("Folder", withButton(outDirField, "Browse…", this::chooseOutDir), null);
        outputs.row("Report name", nameField, "brca → brca.html, brca.csv, brca_stats.csv");
        JPanel which = new JPanel(new FlowLayout(FlowLayout.LEFT, 0, 0));
        which.add(htmlBox);
        which.add(Box.createHorizontalStrut(12));
        which.add(csvBox);
        which.add(Box.createHorizontalStrut(12));
        which.add(statsBox);
        outputs.row("Write", which, null);
        add(outputs);

        Section advanced = new Section("Advanced");
        advanced.row("AF fields", afFieldsField, "INFO fields to read AF from; first present wins");
        advanced.row("Report title", titleField, "blank = built from the filters");
        advanced.row("HTML table rows", left(maxRowsSpinner), "variant rows shown in the HTML report");
        advanced.row("Top N", left(topSpinner), "rows in 'top genes' and similar tables");
        add(advanced);

        significanceBoxes.values().forEach(b -> b.setToolTipText(
                "Matches by term: Pathogenic does not include Likely pathogenic, so tick both for the usual P/LP set."));
        typeBoxes.get("insertion").setToolTipText("Tick Insertion, Deletion and Complex for all indels.");

        logArea.setEditable(false);
        logArea.setFont(new Font(Font.MONOSPACED, Font.PLAIN, 12));
        logArea.setMargin(new Insets(6, 8, 6, 8));
    }

    private void add(Section s) {
        s.setAlignmentX(Component.LEFT_ALIGNMENT);
        formPanel.add(s);
        formPanel.add(Box.createVerticalStrut(6));
    }

    private void show() {
        frame = new JFrame("VCF Analyzer");
        frame.setDefaultCloseOperation(WindowConstants.DO_NOTHING_ON_CLOSE);
        frame.addWindowListener(new WindowAdapter() {
            @Override
            public void windowClosing(WindowEvent e) {
                if (!running || JOptionPane.showConfirmDialog(frame,
                        "An analysis is still running. Quit anyway?\nReport files may be left incomplete.",
                        "Quit", JOptionPane.OK_CANCEL_OPTION, JOptionPane.WARNING_MESSAGE)
                        == JOptionPane.OK_OPTION) {
                    frame.dispose();
                    System.exit(0);
                }
            }
        });
        frame.setContentPane(content());
        frame.getRootPane().setDefaultButton(runButton);
        frame.pack();
        Dimension screen = frame.getGraphicsConfiguration().getBounds().getSize();
        frame.setSize(Math.min(Math.max(frame.getWidth(), 900), screen.width),
                Math.min(Math.max(frame.getHeight(), 860), screen.height - 40));
        frame.setMinimumSize(new Dimension(700, 500));
        frame.setLocationRelativeTo(null);
        frame.setVisible(true);
    }

    /** The whole window: form above, log below, buttons along the bottom. */
    JComponent content() {
        JScrollPane formScroll = new JScrollPane(formPanel);
        formScroll.setBorder(BorderFactory.createEmptyBorder());

        JScrollPane logScroll = new JScrollPane(logArea);
        logScroll.setBorder(BorderFactory.createTitledBorder("Results"));
        logScroll.setPreferredSize(new Dimension(800, 220));

        JSplitPane split = new JSplitPane(JSplitPane.VERTICAL_SPLIT, formScroll, logScroll);
        split.setResizeWeight(0.7);
        split.setBorder(BorderFactory.createEmptyBorder());

        progressBar.setVisible(false);
        progressBar.setPreferredSize(new Dimension(120, progressBar.getPreferredSize().height));
        JPanel status = new JPanel(new FlowLayout(FlowLayout.LEFT, 6, 0));
        status.add(progressBar);
        status.add(statusLabel);

        JPanel buttons = new JPanel(new FlowLayout(FlowLayout.RIGHT, 6, 0));
        buttons.add(openHtmlButton);
        buttons.add(showFolderButton);
        buttons.add(cancelButton);
        buttons.add(runButton);

        JPanel bottom = new JPanel(new BorderLayout());
        bottom.setBorder(BorderFactory.createEmptyBorder(6, 8, 8, 8));
        bottom.add(status, BorderLayout.CENTER);
        bottom.add(buttons, BorderLayout.EAST);

        JPanel root = new JPanel(new BorderLayout());
        root.add(split, BorderLayout.CENTER);
        root.add(bottom, BorderLayout.SOUTH);
        return root;
    }

    private void wireActions() {
        runButton.addActionListener(e -> startRun());
        cancelButton.addActionListener(e -> cancelRun());
        openHtmlButton.addActionListener(e -> open(lastHtml));
        showFolderButton.addActionListener(e -> open(lastOutDir));
        cancelButton.setEnabled(false);
        openHtmlButton.setEnabled(false);
        showFolderButton.setEnabled(false);
    }

    // ---------------------------------------------------------------- file choosers

    private void chooseInput() {
        JFileChooser chooser = new JFileChooser(startDir(inputField.getText()));
        chooser.setDialogTitle("Choose a VCF file");
        chooser.setFileFilter(new FileNameExtensionFilter("VCF files (.vcf, .vcf.gz)", "vcf", "gz", "bgz"));
        if (chooser.showOpenDialog(frame) != JFileChooser.APPROVE_OPTION) {
            return;
        }
        File f = chooser.getSelectedFile();
        inputField.setText(f.getPath());
        prefs.put("lastDir", f.getParent());
        if (outDirField.getText().isBlank()) {
            outDirField.setText(new File(f.getParentFile(), "reports").getPath());
        }
        String current = nameField.getText().trim();
        if (current.isEmpty() || current.equals(autoName)) {
            autoName = reportNameFor(f.getName());
            nameField.setText(autoName);
        }
        statusLabel.setText("Ready.");
    }

    private void chooseOutDir() {
        JFileChooser chooser = new JFileChooser(startDir(outDirField.getText()));
        chooser.setDialogTitle("Choose the output folder");
        chooser.setFileSelectionMode(JFileChooser.DIRECTORIES_ONLY);
        if (chooser.showDialog(frame, "Choose") == JFileChooser.APPROVE_OPTION) {
            outDirField.setText(chooser.getSelectedFile().getPath());
        }
    }

    private File startDir(String fieldText) {
        if (!fieldText.isBlank()) {
            File f = new File(fieldText.trim());
            File dir = f.isDirectory() ? f : f.getParentFile();
            if (dir != null && dir.isDirectory()) {
                return dir;
            }
        }
        String last = prefs.get("lastDir", null);
        return last != null && new File(last).isDirectory() ? new File(last) : null;
    }

    /** "clinvar.vcf.gz" becomes "clinvar". */
    static String reportNameFor(String fileName) {
        String n = fileName;
        for (String ext : new String[]{".gz", ".bgz", ".vcf"}) {
            if (n.toLowerCase().endsWith(ext)) {
                n = n.substring(0, n.length() - ext.length());
            }
        }
        return n.isBlank() ? "report" : n;
    }

    // ---------------------------------------------------------------- running

    /** Turns the form into command-line arguments. Throws IllegalArgumentException with a message for the user. */
    List<String> buildArgs() {
        List<String> a = new ArrayList<>();
        String in = inputField.getText().trim();
        if (in.isEmpty()) {
            throw new IllegalArgumentException("Choose a VCF file to analyze.");
        }
        if (!Files.isRegularFile(Path.of(in))) {
            throw new IllegalArgumentException("Input file not found:\n" + in);
        }
        a.add("--input");
        a.add(in);
        text(a, "--gene", genesField);
        checked(a, "--significance", significanceBoxes);
        if (starsBox.getSelectedIndex() > 0) {
            a.add("--min-stars");
            a.add(String.valueOf(starsBox.getSelectedIndex() - 1));
        }
        text(a, "--chrom", chromField);
        text(a, "--region", regionField);
        checked(a, "--type", typeBoxes);
        text(a, "--max-af", maxAfField);
        text(a, "--min-qual", minQualField);
        if (passOnlyBox.isSelected()) {
            a.add("--pass-only");
        }
        String af = afFieldsField.getText().replace(" ", "").trim();
        if (!af.isEmpty() && !af.equals(String.join(",", CliOptions.DEFAULT_AF_FIELDS))) {
            a.add("--af-field");
            a.add(af);
        }
        text(a, "--title", titleField);
        if (!maxRowsSpinner.getValue().equals(2000)) {
            a.add("--max-html-rows");
            a.add(maxRowsSpinner.getValue().toString());
        }
        if (!topSpinner.getValue().equals(15)) {
            a.add("--top");
            a.add(topSpinner.getValue().toString());
        }

        if (htmlBox.isSelected() || csvBox.isSelected() || statsBox.isSelected()) {
            String dir = outDirField.getText().trim();
            String name = nameField.getText().trim();
            if (dir.isEmpty()) {
                throw new IllegalArgumentException("Choose an output folder, or untick every output.");
            }
            if (name.isEmpty() || name.contains("/") || name.contains("\\")) {
                throw new IllegalArgumentException("Enter a report name without slashes, e.g. brca.");
            }
            Path base = Path.of(dir);
            if (htmlBox.isSelected()) {
                a.add("--html");
                a.add(base.resolve(name + ".html").toString());
            }
            if (csvBox.isSelected()) {
                a.add("--csv");
                a.add(base.resolve(name + ".csv").toString());
            }
            if (statsBox.isSelected()) {
                a.add("--stats-csv");
                a.add(base.resolve(name + "_stats.csv").toString());
            }
        }
        return a;
    }

    private void startRun() {
        if (running) {
            return;
        }
        List<String> args;
        CliOptions o;
        try {
            args = buildArgs();
            o = CliOptions.parse(args.toArray(String[]::new));
        } catch (IllegalArgumentException e) {
            JOptionPane.showMessageDialog(frame, friendly(e), "Check the form", JOptionPane.WARNING_MESSAGE);
            return;
        }
        List<String> existing = new ArrayList<>();
        for (Path p : new Path[]{o.html, o.csv, o.statsCsv}) {
            if (p != null && Files.exists(p)) {
                existing.add(p.getFileName().toString());
            }
        }
        if (!existing.isEmpty() && JOptionPane.showConfirmDialog(frame,
                "Replace " + String.join(", ", existing) + "?", "Files exist",
                JOptionPane.OK_CANCEL_OPTION) != JOptionPane.OK_OPTION) {
            return;
        }

        logArea.setText("$ java -jar vcf-analyzer.jar " + shellJoin(args) + "\n");
        lastHtml = o.html;
        lastOutDir = o.html != null || o.csv != null || o.statsCsv != null ? Path.of(outDirField.getText().trim()) : null;
        cancelRequested = false;
        setRunning(true);
        statusLabel.setText("Scanning " + o.input.getFileName() + "…");

        PrintStream console = new PrintStream(new LogStream(), true, StandardCharsets.UTF_8);
        new SwingWorker<Void, Void>() {
            @Override
            protected Void doInBackground() throws IOException {
                runner = Thread.currentThread();
                try {
                    VcfAnalyzer.run(o, console, console);
                } finally {
                    runner = null;
                    Thread.interrupted(); // worker threads are pooled: don't leave the flag set
                    console.flush();
                }
                return null;
            }

            @Override
            protected void done() {
                setRunning(false);
                try {
                    get();
                    statusLabel.setText("Finished.");
                    openHtmlButton.setEnabled(lastHtml != null && Files.exists(lastHtml));
                    showFolderButton.setEnabled(lastOutDir != null && Files.isDirectory(lastOutDir));
                } catch (ExecutionException e) {
                    if (cancelRequested) {
                        statusLabel.setText("Cancelled.");
                        append("\nCancelled. Report files from this run may be incomplete.\n");
                    } else {
                        Throwable cause = e.getCause();
                        String msg = cause.getMessage() != null ? cause.getMessage() : cause.toString();
                        statusLabel.setText("Failed.");
                        append("\nerror: " + msg + "\n");
                        JOptionPane.showMessageDialog(frame, msg, "Analysis failed", JOptionPane.ERROR_MESSAGE);
                    }
                } catch (InterruptedException e) {
                    Thread.currentThread().interrupt();
                }
            }
        }.execute();
    }

    private void cancelRun() {
        Thread t = runner;
        if (t != null) {
            cancelRequested = true;
            t.interrupt();
            cancelButton.setEnabled(false);
            statusLabel.setText("Cancelling…");
        }
    }

    private void setRunning(boolean r) {
        running = r;
        setEnabledDeep(formPanel, !r);
        runButton.setEnabled(!r);
        cancelButton.setEnabled(r);
        progressBar.setIndeterminate(r);
        progressBar.setVisible(r);
        if (r) {
            openHtmlButton.setEnabled(false);
            showFolderButton.setEnabled(false);
        }
    }

    private void open(Path p) {
        if (p == null) {
            return;
        }
        try {
            if (Desktop.isDesktopSupported() && Desktop.getDesktop().isSupported(Desktop.Action.OPEN)) {
                Desktop.getDesktop().open(p.toFile());
                return;
            }
        } catch (IOException | RuntimeException e) {
            // Fall through to the message below.
        }
        JOptionPane.showMessageDialog(frame, "Could not open it automatically. It is at:\n" + p.toAbsolutePath());
    }

    private void append(String s) {
        logArea.append(s);
        logArea.setCaretPosition(logArea.getDocument().getLength());
    }

    /** Collects what the analysis prints and appends it to the log pane on the event thread. */
    private final class LogStream extends OutputStream {
        private final ByteArrayOutputStream buf = new ByteArrayOutputStream();

        @Override
        public synchronized void write(int b) {
            buf.write(b);
        }

        @Override
        public synchronized void write(byte[] b, int off, int len) {
            buf.write(b, off, len);
        }

        @Override
        public synchronized void flush() {
            if (buf.size() > 0) {
                String s = buf.toString(StandardCharsets.UTF_8);
                buf.reset();
                SwingUtilities.invokeLater(() -> append(s));
            }
        }
    }

    // ---------------------------------------------------------------- helpers

    private static void text(List<String> args, String option, JTextField field) {
        String v = field.getText().trim();
        if (!v.isEmpty()) {
            args.add(option);
            args.add(v);
        }
    }

    private static void checked(List<String> args, String option, Map<String, JCheckBox> boxes) {
        List<String> on = new ArrayList<>();
        boxes.forEach((value, box) -> {
            if (box.isSelected()) {
                on.add(value);
            }
        });
        if (!on.isEmpty()) {
            args.add(option);
            args.add(String.join(",", on));
        }
    }

    /** Turns parser messages that name CLI flags into something that names form fields. */
    private static String friendly(IllegalArgumentException e) {
        String m = e.getMessage() == null ? e.toString() : e.getMessage();
        if (e instanceof NumberFormatException) {
            return "A number field has a value that is not a number:\n" + m.replace("For input string: ", "");
        }
        return m.replace("--region", "Region").replace("--min-stars", "Review stars");
    }

    /** Quotes arguments the way a POSIX shell would need them, for the command echoed in the log. */
    static String shellJoin(List<String> args) {
        StringBuilder sb = new StringBuilder();
        for (String s : args) {
            if (sb.length() > 0) {
                sb.append(' ');
            }
            sb.append(s.matches("[A-Za-z0-9_./:,=+@%-]+") ? s : "'" + s.replace("'", "'\\''") + "'");
        }
        return sb.toString();
    }

    private static Map<String, JCheckBox> checkBoxes(String[][] items) {
        Map<String, JCheckBox> m = new LinkedHashMap<>();
        for (String[] item : items) {
            m.put(item[0], new JCheckBox(item[1]));
        }
        return m;
    }

    private static JPanel grid(Map<String, JCheckBox> boxes, int columns) {
        JPanel p = new JPanel(new GridLayout(0, columns, 8, 0));
        boxes.values().forEach(p::add);
        return p;
    }

    private static JPanel left(JComponent c) {
        JPanel p = new JPanel(new FlowLayout(FlowLayout.LEFT, 0, 0));
        p.add(c);
        return p;
    }

    private static JPanel withButton(JTextField field, String label, Runnable action) {
        JButton b = new JButton(label);
        b.addActionListener(e -> action.run());
        JPanel p = new JPanel(new BorderLayout(6, 0));
        p.add(field, BorderLayout.CENTER);
        p.add(b, BorderLayout.EAST);
        return p;
    }

    private static void setEnabledDeep(Container c, boolean enabled) {
        for (Component child : c.getComponents()) {
            if (!(child instanceof JLabel)) {
                child.setEnabled(enabled);
            }
            if (child instanceof Container inner) {
                setEnabledDeep(inner, enabled);
            }
        }
    }

    /** Fills the scroll pane's width so the form never scrolls sideways. */
    private static final class WidthTrackingPanel extends JPanel implements Scrollable {
        @Override
        public Dimension getPreferredScrollableViewportSize() {
            return getPreferredSize();
        }

        @Override
        public int getScrollableUnitIncrement(Rectangle visible, int orientation, int direction) {
            return 16;
        }

        @Override
        public int getScrollableBlockIncrement(Rectangle visible, int orientation, int direction) {
            return visible.height - 32;
        }

        @Override
        public boolean getScrollableTracksViewportWidth() {
            return true;
        }

        @Override
        public boolean getScrollableTracksViewportHeight() {
            return false;
        }
    }

    /** A titled group of rows: label, field, and an optional hint under the field. */
    private static final class Section extends JPanel {
        private int rows;

        Section(String title) {
            super(new GridBagLayout());
            setBorder(BorderFactory.createCompoundBorder(
                    BorderFactory.createTitledBorder(title), BorderFactory.createEmptyBorder(2, 6, 6, 6)));
        }

        void row(String label, JComponent field, String hint) {
            GridBagConstraints c = new GridBagConstraints();
            c.gridy = rows++;
            c.insets = new Insets(3, 3, 3, 6);
            c.anchor = GridBagConstraints.LINE_START;

            c.gridx = 0;
            add(new JLabel(label), c);

            c.gridx = 1;
            c.weightx = 1;
            c.fill = GridBagConstraints.HORIZONTAL;
            add(field, c);

            if (hint != null) {
                JLabel h = new JLabel(hint);
                h.setFont(h.getFont().deriveFont(h.getFont().getSize2D() - 1.5f));
                h.setForeground(UIManager.getColor("Label.disabledForeground"));
                c.gridy = rows++;
                c.insets = new Insets(0, 5, 4, 6);
                add(h, c);
                if (field.getToolTipText() == null) {
                    field.setToolTipText(hint);
                }
            }
        }

        @Override
        public Dimension getMaximumSize() {
            return new Dimension(Integer.MAX_VALUE, getPreferredSize().height);
        }
    }
}
