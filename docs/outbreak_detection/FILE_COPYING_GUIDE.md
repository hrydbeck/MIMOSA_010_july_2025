# File Copying Configuration

The MIMOSA outbreak detection system can automatically copy intermediate files and alerts to backup locations after processing.

## Configuration Options

Add the following section to your `config.json`:

```json
{
  "file_copying": {
    "enabled": false,
    "copy_intermediate_files": true,
    "copy_alerts": true,
    "intermediate_files_destination": "/mnt/backup/mimosa/intermediate_files",
    "alerts_destination": "/mnt/backup/mimosa/alerts",
    "_comment": "Set enabled=true to copy files. Paths must be absolute and writable."
  }
}
```

### Configuration Parameters

| Parameter                        | Type    | Default | Description                                                   |
| -------------------------------- | ------- | ------- | ------------------------------------------------------------- |
| `enabled`                        | boolean | `false` | Master switch to enable/disable file copying                  |
| `copy_intermediate_files`        | boolean | `true`  | Whether to copy intermediate files (profiles, clusters, etc.) |
| `copy_alerts`                    | boolean | `true`  | Whether to copy generated alerts                              |
| `intermediate_files_destination` | string  | -       | Absolute path where intermediate files should be copied       |
| `alerts_destination`             | string  | -       | Absolute path where alerts should be copied                   |

## What Gets Copied

### Intermediate Files

- **Source**: `outbreak_detection/intermediate_files/`
- **Contents**:
  - `profiles_for_reportree/` - Profile and metadata files
  - `clusters/` - ReporTree analysis results
  - `fast_profiles/` - Fast profile comparison results
- **Destination**: `{intermediate_files_destination}/intermediate_files/`

### Alerts

- **Source**: `alerts/`
- **Contents**:
  - `reportree/` - ReporTree-based alerts
  - `fast/` - Fast profile-based alerts
- **Destination**: `{alerts_destination}/alerts/`

## Usage Examples

### Enable Copying to Network Storage

```json
{
  "file_copying": {
    "enabled": true,
    "copy_intermediate_files": true,
    "copy_alerts": true,
    "intermediate_files_destination": "/mnt/shared/mimosa_backup/intermediate",
    "alerts_destination": "/mnt/shared/mimosa_backup/alerts"
  }
}
```

### Copy Only Alerts

```json
{
  "file_copying": {
    "enabled": true,
    "copy_intermediate_files": false,
    "copy_alerts": true,
    "alerts_destination": "/var/log/mimosa/alerts"
  }
}
```

### Copy to Local Backup Directory

```json
{
  "file_copying": {
    "enabled": true,
    "copy_intermediate_files": true,
    "copy_alerts": true,
    "intermediate_files_destination": "/home/mimosa/backup/intermediate",
    "alerts_destination": "/home/mimosa/backup/alerts"
  }
}
```

## Requirements

1. **Absolute Paths**: All destination paths must be absolute (start with `/`)
2. **Writable Directories**: The system must have write permission to destination directories
3. **Sufficient Space**: Ensure backup locations have enough disk space
4. **Network Access**: If using network paths, ensure they are mounted and accessible

## Behavior

- **Automatic Creation**: Destination directories are created automatically if they don't exist
- **Overwrite**: Existing backup files are overwritten on each run
- **Complete Copy**: The entire directory structure is copied (not incremental)
- **Error Handling**: Copy failures are logged but don't stop the main analysis
- **Timing**: Files are copied after all analysis is complete

## Troubleshooting

### Permission Issues

```bash
# Ensure directories are writable
chmod 755 /path/to/backup/directory
chown user:group /path/to/backup/directory
```

### Network Mount Issues

```bash
# Check if network paths are mounted
df -h | grep /mnt/shared

# Mount if needed
sudo mount -t cifs //server/share /mnt/shared -o username=user
```

### Disk Space

```bash
# Check available space
df -h /path/to/backup/directory
```

## Log Messages

When file copying is enabled, you'll see these messages:

```
📋 Copying files to backup locations...
📁 Copied intermediate files to: /mnt/backup/mimosa/intermediate_files/intermediate_files
📁 Copied alerts to: /mnt/backup/mimosa/alerts/alerts
```

If there are issues:

```
⚠️ intermediate_files_destination not configured
❌ Error copying files: [Errno 13] Permission denied
💡 Check that destination directories are writable and have sufficient space
```
