FROM mono

# Install OpenJDK-11
RUN apt-get update && \
	apt-get install -y libgomp1 && \
	apt-get install -y openjdk-11-jdk && \
	apt-get install -y python3 && \
  apt-get install -y python3-pip && \
  apt-get install -y git && \
  apt-get install -y clang && \
  apt-get install -y python-clang && \
  apt-get install -y wget && \
  apt-get clean && \
  rm -rf /var/lib/apt/lists/*;

RUN mkdir -p /app
WORKDIR /app

COPY requirements.txt ./

RUN pip3 install --no-cache-dir --upgrade pip && \
    pip3 install --no-cache-dir -r requirements.txt

RUN pip3 install cython
RUN pip3 install pycparser
RUN pip3 install pythonnet

# Copy fragpipe into the container
COPY fragpipe /fragpipe/

# Copy configs into the container
COPY configs /configs/

# Copy python folder into the container
COPY workflow /workflow/

# Create Mounting Points for output and input
RUN mkdir /input
RUN mkdir /output
VOLUME /input /output

# Setup JAVA_HOME -- useful for docker commandline
ENV JAVA_HOME /usr/lib/jvm/java-11-openjdk-amd64/
RUN export JAVA_HOME

COPY ./env /app/
COPY ./open_search /app/
COPY ./run /app
COPY ./detect_substitutions /app/
COPY ./create_report /app/
COPY ./create_dataset_report /app/

ENV DISPLAY=:99
ENV DBUS_SESSION_BUS_ADDRESS=/dev/null

ENTRYPOINT ["/app/run"]

CMD ["run"]

