#!/usr/bin/env bash
# Build without Maven: needs only a JDK (17+).
#   ./build.sh        compile and package target/vcf-analyzer.jar
#   ./build.sh test   also run the unit tests (downloads the JUnit runner once into lib/)
set -euo pipefail
cd "$(dirname "$0")"

JUNIT_VERSION=1.10.2
JUNIT_JAR="lib/junit-platform-console-standalone-${JUNIT_VERSION}.jar"

rm -rf target/classes target/test-classes
mkdir -p target/classes
javac --release 17 -d target/classes $(find src/main/java -name '*.java')
jar --create --file target/vcf-analyzer.jar --main-class org.vcfanalyzer.VcfAnalyzer -C target/classes .
echo "Built target/vcf-analyzer.jar"

if [[ "${1:-}" == "test" ]]; then
  if [[ ! -f "$JUNIT_JAR" ]]; then
    mkdir -p lib
    echo "Downloading JUnit console runner ${JUNIT_VERSION}..."
    curl -fsSL -o "$JUNIT_JAR" \
      "https://repo1.maven.org/maven2/org/junit/platform/junit-platform-console-standalone/${JUNIT_VERSION}/junit-platform-console-standalone-${JUNIT_VERSION}.jar"
  fi
  mkdir -p target/test-classes
  javac --release 17 -cp "target/classes:$JUNIT_JAR" -d target/test-classes $(find src/test/java -name '*.java')
  java -jar "$JUNIT_JAR" execute --class-path "target/classes:target/test-classes" --scan-class-path --disable-banner
fi
